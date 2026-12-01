/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's secondary structure (plugin › Sequence, Band): Mol*'s computed assignment where the structure has it, else
// the model's own; a file's bends are turns, a computed one's are not; the computed one arriving after the first
// description describes the band again; an assembly's copies share one ranges node.

import { readFileSync } from 'node:fs';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import type { Node } from '@molstar/core/repr/tree';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { SecondaryStructureType } from '@molstar/model/model/structure/model/types';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { SecondaryStructureProvider as ComputedSecondaryStructure } from '@molstar/model/props/computed/secondary-structure';
import { type Location, location, type SeqViewer } from '@molstar/seqx-viewer/headless';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { CollapsedCopies, describeStructure, secondaryCategory } from '../describe.js';
import { Sequence } from '../index.js';
import type { StructTargetReader } from '../../../selection/reader.js';
import { bundleTarget } from '../../../selection/pick.js';

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function plugin() {
  p = (await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] })) as StructPluginInternals;
  return p;
}

/** An mmCIF loaded as the host's; `visuals: false`: no representation (no cartoon computing the assignment). */
async function loadCif(q: StructPluginInternals, data: string, visuals = true) {
  const r = await q.api.data.loadData({ data, format: 'mmcif', visuals }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await q.settle();
  return r.value.structures[0];
}

/** The nodes of a kind in a described root (the text view's repeats left out). */
function nodes(root: Node, kind: string): Node[] {
  const out: Node[] = [];
  const walk = (n: Node) => {
    if (n.kind === kind) out.push(n);
    if (n.kind === 'view' && n.id === 'text') return;
    for (const c of n.children ?? []) walk(c);
  };
  walk(root);
  return out;
}

type Rows = {
  start: ArrayLike<number>;
  end: ArrayLike<number>;
  category: { dict: string[]; codes: ArrayLike<number> };
};
/** A ranges node's rows as `[start, end, category]`. */
const rowsOf = (n: Node) => {
  const r = n.params?.rows as Rows;
  return Array.from(r.start, (s, i) => [s, r.end[i], r.category.dict[r.category.codes[i]]] as const);
};
const ssRows = (root: Node) => nodes(root, 'ranges').flatMap(rowsOf);

const ctx = () => ({ runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() });

/** 1CBS without its helices and sheets (`struct_conf`, `struct_sheet_range`): a file with no assignment. */
function withoutAssignment(): string {
  const cif = readFileSync(new URL('1cbs_updated.cif', Examples), 'utf8');
  return cif
    .split('\n#\n')
    .filter((b) => !/^_struct_(conf|conf_type|sheet|sheet_range|sheet_order|sheet_hbond)\./m.test(b))
    .join('\n#\n');
}

/**
 * One chain of `residues` alanines (CA only, a helix at 3 to 12 in the file) and an assembly of `copies` copies of it
 * (translations): a large assembly of one assignment.
 */
export function assemblyCif(copies: number, residues = 120): string {
  const l = ['data_ASM', '_entry.id ASM', 'loop_', '_entity.id', '_entity.type', '_entity.pdbx_description'];
  l.push("1 polymer 'coat protein'", 'loop_', '_entity_poly_seq.entity_id', '_entity_poly_seq.num');
  l.push('_entity_poly_seq.mon_id', '_entity_poly_seq.hetero');
  for (let i = 1; i <= residues; i++) l.push(`1 ${i} ALA n`);
  l.push('loop_', '_struct_conf.conf_type_id', '_struct_conf.id', '_struct_conf.beg_label_comp_id');
  l.push('_struct_conf.beg_label_asym_id', '_struct_conf.beg_label_seq_id', '_struct_conf.end_label_comp_id');
  l.push('_struct_conf.end_label_asym_id', '_struct_conf.end_label_seq_id');
  l.push('HELX_P HELX_P1 ALA A 3 ALA A 12', 'HELX_P HELX_P2 ALA A 40 ALA A 60');
  l.push('loop_', '_pdbx_struct_assembly.id', '_pdbx_struct_assembly.details', "1 'author_defined_assembly'");
  l.push('loop_', '_pdbx_struct_assembly_gen.assembly_id', '_pdbx_struct_assembly_gen.oper_expression');
  l.push('_pdbx_struct_assembly_gen.asym_id_list', `1 '(1-${copies})' A`);
  l.push('loop_', '_pdbx_struct_oper_list.id', '_pdbx_struct_oper_list.type');
  for (const k of ['1_1', '1_2', '1_3', '2_1', '2_2', '2_3', '3_1', '3_2', '3_3'])
    l.push(`_pdbx_struct_oper_list.matrix[${k[0]}][${k[2]}]`);
  for (const k of ['1', '2', '3']) l.push(`_pdbx_struct_oper_list.vector[${k}]`);
  for (let i = 1; i <= copies; i++) l.push(`${i} 'translation' 1 0 0 0 1 0 0 0 1 ${i * 50} 0 0`);
  l.push('loop_');
  for (const c of ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id'])
    l.push(`_atom_site.${c}`);
  for (const c of ['label_entity_id', 'label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id'])
    l.push(`_atom_site.${c}`);
  l.push('_atom_site.pdbx_PDB_model_num');
  for (let i = 1; i <= residues; i++) l.push(`ATOM ${i} C CA ALA A 1 ${i} ${(i * 3.8).toFixed(1)} 0.0 0.0 A ${i} 1`);
  return `${l.join('\n')}\n`;
}

describe('the residue classes', () => {
  it('a bend is a turn when the file lists it (`bends`), coil when computed; helices, strands, turns, coil', () => {
    const F = SecondaryStructureType.Flag;
    expect(secondaryCategory(F.Bend, true)).toBe('turn');
    expect(secondaryCategory(F.Bend, false)).toBeUndefined();
    expect(secondaryCategory(SecondaryStructureType.create(F.Helix | F.Helix3Ten), false)).toBe('helix');
    expect(secondaryCategory(SecondaryStructureType.create(F.Beta | F.BetaStrand), false)).toBe('strand');
    expect(secondaryCategory(F.Turn, false)).toBe('turn');
    expect(secondaryCategory(F.None, true)).toBeUndefined();
  });
});

describe('which assignment', () => {
  it("the model's own without a computed one; the computed one once the structure has it (computed ?? own)", async () => {
    const q = await plugin();
    const bytes = new Uint8Array(readFileSync(new URL('1tup.bcif', Examples)));
    const r = await q.commands.run('data.load-files', { files: [{ name: '1tup.bcif', bytes }] });
    if (!r.ok) throw new Error(r.message);
    await q.settle();
    const loaded = q.models.scene.structureData((r.value as LoadResult).structures[0])!;
    // a structure of the same model with nothing computed on it: the file's assignment
    const fresh = Structure.ofModel(loaded.model);
    expect(ComputedSecondaryStructure.get(fresh).value).toBeUndefined();
    const own = ssRows(describeStructure(fresh, '1TUP'));
    expect(own.length).toBeGreaterThan(0);
    // DSSP computed on it: the computed one is read, and differs from the file's
    await ComputedSecondaryStructure.attach(ctx(), fresh, { type: { name: 'dssp', params: {} } } as never);
    expect(ComputedSecondaryStructure.get(fresh).value).toBeDefined();
    const computed = ssRows(describeStructure(fresh, '1TUP'));
    expect(computed.length).toBeGreaterThan(0);
    expect(computed).not.toEqual(own);
  });

  it('a file without helices and sheets, no cartoon: the computed assignment arrives after the first description, the band is described again with it', async () => {
    const q = await plugin();
    const viewer: SeqViewer = await q.models.sequence.viewer();
    // what the band was given, each description in turn
    const load = vi.spyOn(viewer, 'load');
    // no cartoon: nothing computes the assignment but the band
    const ref = await loadCif(q, withoutAssignment(), false);
    const described = load.mock.calls.map((c) => c[0] as Node);
    expect(described.length).toBeGreaterThanOrEqual(2);
    // the first description had no assignment to read; the last has the computed one's (DSSP)
    expect(ssRows(described[0])).toEqual([]);
    expect(ssRows(described[described.length - 1]).length).toBeGreaterThan(0);
    expect(ComputedSecondaryStructure.get(q.models.scene.structureData(ref)!.root).value).toBeDefined();
  });
});

/** `chains` distinct chains of one entity (a deposited model, no assembly), `residues` alanines each (CA only). */
function chainsCif(chains: number, residues = 20): string {
  const l = ['data_CHN', '_entry.id CHN', 'loop_', '_entity.id', '_entity.type', '_entity.pdbx_description'];
  l.push("1 polymer 'coat protein'", 'loop_', '_entity_poly_seq.entity_id', '_entity_poly_seq.num');
  l.push('_entity_poly_seq.mon_id', '_entity_poly_seq.hetero');
  for (let i = 1; i <= residues; i++) l.push(`1 ${i} ALA n`);
  l.push('loop_');
  for (const c of ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id'])
    l.push(`_atom_site.${c}`);
  for (const c of ['label_entity_id', 'label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id'])
    l.push(`_atom_site.${c}`);
  l.push('_atom_site.pdbx_PDB_model_num');
  let id = 1;
  for (let c = 0; c < chains; c++) {
    const name = String.fromCharCode(65 + c);
    for (let i = 1; i <= residues; i++)
      l.push(`ATOM ${id++} C CA ALA ${name} 1 ${i} ${(i * 3.8).toFixed(1)} ${c * 20}.0 0.0 ${name} ${i} 1`);
  }
  return `${l.join('\n')}\n`;
}

describe('copies', () => {
  /** The units the band's hover of `loc` lights in 3D: their count. */
  async function litUnits(q: StructPluginInternals, ref: string, loc: Location): Promise<number> {
    const v = q.models.sequence.current as SeqViewer;
    v.hover.setLocation(loc, { test: true });
    await q.settle();
    const target = q.models.hover.on('sequence').value?.target;
    const l = target && (q.targets as StructTargetReader).resolveLoci(target).loci.get(ref);
    v.hover.clear({ test: true });
    return l ? l.elements.length : 0;
  }

  async function assembly(copies: number) {
    const q = await plugin();
    const ref = await loadCif(q, assemblyCif(copies));
    const r = await q.commands.run('structure.set-assembly', { structure: ref, assembly: '1' });
    if (!r.ok) throw new Error(r.message);
    await q.settle();
    return { q, ref: q.models.sequence.structure.value! };
  }

  /** The units a band click on `loc`'s residue selects in 3D (Seq*'s select behavior's click, the plugin's pick). */
  async function clickedUnits(q: StructPluginInternals, ref: string, system: string, at: number): Promise<number> {
    const v = q.models.sequence.current as SeqViewer;
    await q.commands.run('selection.clear');
    const hit = { system, position: at + 0.5, layer: 'letters' };
    v.behaviors.get('select').click(undefined, hit, { shift: false, mod: false, alt: false, space: false });
    await q.settle();
    return q.models.selection.lociOf(ref)?.elements.length ?? 0;
  }

  it("an assembly's 60 copies of a chain: one block for them all, the count said once; its hover and click mark every copy", async () => {
    const { q, ref } = await assembly(60);
    const root = (q.models.sequence.current as SeqViewer).spec.root.value;
    const units = nodes(root, 'unit');
    // no operator: the row stands for every copy (the link joins them all)
    expect(units.map((n) => [n.params?.label, n.params?.operator])).toEqual([['A ×60', undefined]]);
    const ranges = nodes(root, 'ranges');
    expect(ranges.map((n) => [n.id, n.params?.target])).toEqual([['ss-u0', '/data/structure/u0']]);
    expect(rowsOf(ranges[0])).toEqual([
      [2, 12, 'helix'],
      [39, 60, 'helix'],
    ]);
    // a residue and a helix of the block: every copy lit (the author: "selection too, mark all copies")
    const unit = '/data/structure/u0';
    expect(await litUnits(q, ref, location({ parts: [{ system: unit, ranges: [5, 6] }] }))).toBe(60);
    expect(await litUnits(q, ref, location({ parts: [{ system: unit, ranges: [2, 12] }] }))).toBe(60);
    // a click on its residue selects it on every copy
    expect(await clickedUnits(q, ref, unit, 5)).toBe(60);
    // every chain apart: a section a chain (one here), its copies still one block marking them all
    const r = await q.commands.run('sequence.set-chains', { structure: ref, chains: 'all', apart: true });
    if (!r.ok) throw new Error(r.message);
    await q.settle();
    const apartRoot = (q.models.sequence.current as SeqViewer).spec.root.value;
    const apart = nodes(apartRoot, 'unit');
    expect(apart.map((n) => [n.params?.label, n.params?.operator])).toEqual([['A ×60', undefined]]);
    expect(nodes(apartRoot, 'section').map((n) => n.id)).toEqual(['u0']);
    expect(await litUnits(q, ref, location({ parts: [{ system: unit, ranges: [5, 6] }] }))).toBe(60);
    expect(await clickedUnits(q, ref, unit, 5)).toBe(60);
  });

  it('a Shift+click on the copies row spans on every copy; all of it selected, it is removed from every copy', async () => {
    const { q, ref } = await assembly(60);
    const v = q.models.sequence.current as SeqViewer;
    const unit = '/data/structure/u0';
    const click = async (at: number, shift: boolean) => {
      const hit = { system: unit, position: at + 0.5, layer: 'letters' };
      v.behaviors.get('select').click(undefined, hit, { shift, mod: false, alt: false, space: false });
      await q.settle();
    };
    await q.commands.run('selection.clear');
    await click(5, false);
    await click(20, true);
    const sizes = () => (q.models.selection.lociOf(ref)?.elements ?? []).map((e) => OrderedSet.size(e.indices));
    // residues 5 to 20 (a CA each) on each of the 60 copies, never 5 on 59 and 5-20 on the first
    expect(sizes()).toHaveLength(60);
    expect(new Set(sizes())).toEqual(new Set([16]));
    // Shift+click back to 5: the span all selected on every copy (`contains` per unit), removed from every copy
    await click(5, true);
    expect(sizes()).toEqual([]);
  });

  it('a click on the copies row: a residue any copy has selected (the canvas’s) leaves every copy; else it joins every copy', async () => {
    const { q, ref } = await assembly(60);
    const v = q.models.sequence.current as SeqViewer;
    const unit = '/data/structure/u0';
    const click = async (at: number) => {
      const hit = { system: unit, position: at + 0.5, layer: 'letters' };
      v.behaviors.get('select').click(undefined, hit, { shift: false, mod: false, alt: false, space: false });
      await q.settle();
    };
    const units = () => q.models.selection.lociOf(ref)?.elements.length ?? 0;
    // residue 5 (a CA) on the 7th copy alone, as a canvas click selects it
    const s = q.models.scene.structureData(ref)!;
    const u = s.units[6];
    const one = StructureElement.Loci(s, [
      { unit: u, indices: OrderedSet.ofSingleton(4 as StructureElement.UnitIndex) },
    ]);
    await q.commands.run('selection.clear');
    await q.commands.run('selection.set', { target: bundleTarget(ref, one) });
    expect(units()).toBe(1);
    // the row shows it selected: a click removes it from every copy
    await click(4);
    expect(units()).toBe(0);
    // none selected: a click adds it to every copy, and again removes it from all
    await click(4);
    expect(units()).toBe(60);
    await click(4);
    expect(units()).toBe(0);
  });

  it('twelve distinct chains of one entity (no assembly): a block each, named by its chain, never one ×12 block', async () => {
    const q = await plugin();
    await loadCif(q, chainsCif(12));
    const root = (q.models.sequence.current as SeqViewer).spec.root.value;
    expect(nodes(root, 'unit').map((n) => n.params?.label)).toEqual('ABCDEFGHIJKL'.split(''));
  });

  it('copies under `CollapsedCopies`: a block each, its secondary structure on its unit (a helix hovered lights its copy alone)', async () => {
    const { q, ref } = await assembly(3);
    const root = (q.models.sequence.current as SeqViewer).spec.root.value;
    expect(nodes(root, 'unit').map((n) => n.params?.label)).toEqual(['A', 'A', 'A']);
    const ranges = nodes(root, 'ranges');
    expect(ranges.map((n) => [n.id, n.params?.target])).toEqual([
      ['ss-u0', '/data/structure/u0'],
      ['ss-u1', '/data/structure/u1'],
      ['ss-u2', '/data/structure/u2'],
    ]);
    // one assignment for the copies: the same rows
    expect(rowsOf(ranges[1])).toEqual(rowsOf(ranges[0]));
    // a helix element's extent is on its node's target: the copy hovered alone
    const target = ranges[1].params?.target as string;
    expect(await litUnits(q, ref, location({ parts: [{ system: target, ranges: [2, 12] }] }))).toBe(1);
    expect(CollapsedCopies).toBe(10);
  });
});
