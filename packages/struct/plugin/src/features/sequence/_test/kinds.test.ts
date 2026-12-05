/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's kinds (plugin › Sequence, Band, Kinds) on 1CBS (one protein chain, its retinoic acid, its water): the
// ligands a chip each by default, each kind a step of `sequence.set-kinds`, v5's Everything every kind; a chip lights
// and selects its ligand's atoms as a residue's cell does its residue. On 1TUP (its zinc ions) the chips follow the
// chains shown and are told apart by chain; on a small assembly their copies collapse as a chain's do. Each structure
// loaded once a file, its band and selection restored after each test.

import { readFileSync } from 'node:fs';
import type { Node } from '@molstar/core/repr/tree';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties } from '@molstar/model/model/structure/structure/properties';
import { location, type SeqViewer, structureFacts } from '@molstar/seq-viewer/headless';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { StructTargetReader } from '../../../selection/reader.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { bandKinds } from '../band.js';
import { buildLinkTable, DescribedComplex, lociOfTarget } from '../describe.js';
import { Sequence } from '../index.js';

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);

type Loaded = { q: StructPluginInternals; ref: string };

async function loadFile(name: string): Promise<Loaded> {
  const q = (await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] })) as StructPluginInternals;
  const bytes = new Uint8Array(readFileSync(new URL(name, Examples)));
  const r = await q.commands.run('data.load-files', { files: [{ name, bytes }] });
  if (!r.ok) throw new Error(r.message);
  await q.settle();
  return { q, ref: (r.value as LoadResult).structures[0] };
}

/** The band as a new structure's again, the selection and the hover cleared: what a test changed. */
async function restore({ q, ref }: Loaded) {
  const model = q.models.sequence as unknown as Internals;
  model.setBands(new Map());
  await model.redescribe(ref);
  await q.commands.run('selection.clear');
  await q.settle();
}

type Internals = { setBands(b: ReadonlyMap<string, object>): void; redescribe(ref: string): Promise<void> };

let cbs: Loaded;
let tup: Loaded;
let p: StructPluginInternals | undefined;
beforeAll(async () => {
  cbs = await loadFile('1cbs_full.bcif');
  tup = await loadFile('1tup.bcif');
});
afterAll(async () => {
  await cbs.q.dispose();
  await tup.q.dispose();
});
afterEach(async () => {
  await restore(cbs);
  await restore(tup);
});

/** 1CBS, its band a new structure's. */
const make = async () => {
  p = cbs.q;
  return cbs;
};

async function ok(r: Promise<{ ok: boolean; message?: string; result?: { changed?: boolean } }>) {
  const out = await r;
  if (!out.ok) throw new Error(out.message);
  await p!.settle();
  return out;
}

const viewerOf = (q: StructPluginInternals) => q.models.sequence.current as SeqViewer;
const factsOf = (q: StructPluginInternals) => {
  const v = viewerOf(q);
  const model = v.spec.model.value;
  return structureFacts({ model, overlay: v.store.currentOverlay(model) }, DescribedComplex)!;
};
/** The described molecules' classes, in order. */
function classes(q: StructPluginInternals): string[] {
  const out: string[] = [];
  const walk = (n: Node) => {
    if (n.kind === 'molecule') out.push(n.params?.class as string);
    for (const c of n.children ?? []) walk(c);
  };
  walk(viewerOf(q).spec.root.value);
  return out;
}
const steps = (q: StructPluginInternals) => q.models.history.steps.value.length;
const comps = (l: StructureElement.Loci | undefined) => {
  const out = new Set<string>();
  if (l) StructureElement.Loci.forEachLocation(l, (loc) => out.add(StructureProperties.atom.label_comp_id(loc)));
  return [...out].sort();
};

describe('the band’s kinds', () => {
  it('the ligands by default, a chip each after the polymers; ions, water and sugars off', async () => {
    const { q, ref } = await make();
    expect(q.models.sequence.band(ref).kinds).toEqual(['ligands']);
    expect(classes(q)).toEqual(['ligand']);
    // the protein, then its retinoic acid
    expect(factsOf(q).units.map((u) => u.kind)).toEqual(['polymer', 'other']);
    // the chip named by its component (one residue), not its chain
    const unit = (id: string) =>
      (viewerOf(q).spec.root.value.children ?? [])
        .flatMap((n) => n.children ?? [])
        .find((n) => n.kind === 'complex')
        ?.children?.find((c) => c.id === id);
    expect(unit('h0')?.params?.label).toBe('REA');
  });

  it('set-kinds: one step, in their order; the same again no step; undo; an unknown kind refused', async () => {
    const { q, ref } = await make();
    const before = steps(q);
    const r = await ok(q.commands.run('sequence.set-kinds', { kinds: ['water', 'ligands', 'water'] }));
    expect(r).toMatchObject({ message: 'The band shows ligands and water too' });
    expect(steps(q)).toBe(before + 1);
    expect(q.models.sequence.band(ref).kinds).toEqual(['ligands', 'water']);
    expect(classes(q)).toEqual(['ligand', 'water']);
    expect((await ok(q.commands.run('sequence.set-kinds', { kinds: ['ligands', 'water'] }))).result?.changed).toBe(
      false,
    );
    await ok(q.commands.run('sequence.set-kinds', { kinds: [] }));
    expect(classes(q)).toEqual([]);
    expect(factsOf(q).units.map((u) => u.kind)).toEqual(['polymer']);
    await ok(q.commands.run('history.undo'));
    expect(classes(q)).toEqual(['ligand', 'water']);
    const bad = await q.commands.run('sequence.set-kinds', { kinds: ['proteins'] as never });
    expect(bad).toMatchObject({ ok: false, code: 'invalid' });
    expect(steps(q)).toBe(before + 1);
  });

  it("set-everything (v5's Everything) is every kind as `kinds`; off is the polymers alone", async () => {
    const { q, ref } = await make();
    await ok(q.commands.run('sequence.set-everything', { on: true }));
    expect(q.models.sequence.band(ref)).toMatchObject({ kinds: ['ligands', 'ions', 'water', 'sugars'] });
    expect(q.models.sequence.band(ref).everything).toBeUndefined();
    expect(classes(q)).toEqual(['ligand', 'water']);
    expect((await ok(q.commands.run('sequence.set-everything', { on: true }))).result?.changed).toBe(false);
    await ok(q.commands.run('sequence.set-everything', { on: false }));
    expect(q.models.sequence.band(ref).kinds).toEqual([]);
  });

  it('a band of an older session saying `everything` reads as every kind; a kinds change writes `kinds`', async () => {
    const { q, ref } = await make();
    const { kinds: _, ...band } = q.models.sequence.band(ref);
    const model = q.models.sequence as unknown as Internals;
    model.setBands(new Map([[ref, { ...band, everything: true }]]));
    await model.redescribe(ref);
    await q.settle();
    expect(bandKinds(q.models.sequence.band(ref))).toEqual(['ligands', 'ions', 'water', 'sugars']);
    expect(classes(q)).toEqual(['ligand', 'water']);
    await ok(q.commands.run('sequence.set-kinds', { kinds: ['ligands'] }));
    expect(q.models.sequence.band(ref).everything).toBeUndefined();
    expect(classes(q)).toEqual(['ligand']);
  });

  it('a band of an older session without `kinds` keeps its look: the polymers alone', async () => {
    const { q, ref } = await make();
    const { kinds: _, ...band } = q.models.sequence.band(ref);
    const model = q.models.sequence as unknown as Internals;
    model.setBands(new Map([[ref, band]]));
    await model.redescribe(ref);
    await q.settle();
    expect(bandKinds(q.models.sequence.band(ref))).toEqual([]);
    expect(classes(q)).toEqual([]);
  });

  it('apart: the chips of a chain after it, in its section', async () => {
    const { q } = await make();
    await ok(q.commands.run('sequence.set-chains', { chains: 'all', apart: true }));
    const main = (viewerOf(q).spec.root.value.children ?? [])
      .find((n) => n.kind === 'views')!
      .children!.find((v) => v.id === 'main')!;
    const sections = (main.children ?? []).filter((n) => n.kind === 'section');
    expect(sections.map((s) => s.id)).toEqual(['u0']);
    expect(sections[0].children!.filter((c) => c.kind === 'block').map((c) => c.id)).toEqual(['chain', 'h0']);
  });
});

describe('a chip is linked as a residue', () => {
  it('a hover on the chip lights its ligand in 3D; a click selects it', async () => {
    const { q, ref } = await make();
    const v = viewerOf(q);
    const chip = factsOf(q).units.find((u) => u.kind === 'other')!;
    const reader = q.targets as StructTargetReader;
    v.hover.setLocation(location({ parts: [{ system: chip.address, ranges: [0, 1] }] }), { band: true });
    await q.settle();
    const lit = q.models.hover.on('sequence').value;
    expect(comps(reader.resolveLoci(lit!.target!).loci.get(ref))).toEqual(['REA']);
    // Seq*'s select behavior's click on the chip (what its input does with the pixel's hit)
    const hit = { system: chip.address, position: 0.5, section: 'structure', layer: 'letters' };
    const mods = { shift: false, mod: false, alt: false, space: false };
    expect(v.behaviors.get('select').click('structure', hit, mods, 1)).toBe(true);
    await q.settle();
    expect(comps(q.models.selection.lociOf(ref))).toEqual(['REA']);
  });
});

/** The described complex's units: each chip's label, in order. */
function chipLabels(q: StructPluginInternals): string[] {
  const complex = (viewerOf(q).spec.root.value.children ?? [])
    .flatMap((n) => n.children ?? [])
    .find((n) => n.kind === 'complex');
  return (complex?.children ?? []).filter((c) => c.id.startsWith('h')).map((c) => c.params?.label as string);
}

describe('chips follow the chains and are told apart', () => {
  it('a component on more than one chip is named with its chain; a single one plainly', async () => {
    const { q } = tup;
    p = q;
    await ok(q.commands.run('sequence.set-kinds', { kinds: ['ligands', 'ions'] }));
    const labels = chipLabels(q);
    expect(labels.length).toBeGreaterThan(1);
    // every zinc a chip of its own chain: `ZN · F`, never three `ZN`
    expect(labels.every((l) => /^ZN · \w+$/.test(l))).toBe(true);
    expect(new Set(labels).size).toBe(labels.length);
    // a single component keeps its plain name (1CBS's REA)
    p = cbs.q;
    expect(chipLabels(cbs.q)).toEqual(['REA']);
  });

  it('the chains shown: a chain picked shows its own chips only; None none', async () => {
    const { q, ref } = tup;
    p = q;
    await ok(q.commands.run('sequence.set-kinds', { kinds: ['ions'] }));

    const chips = () => factsOf(q).units.filter((u) => u.kind !== 'polymer');
    const all = chips().length;
    expect(all).toBeGreaterThan(1);
    // a protein chain picked: the zinc of its author chain alone
    const protein = q.models.sequence.chains(ref).find((c) => c.entity.includes('P53'))!;
    await ok(q.commands.run('sequence.set-chains', { chains: [protein.id] }));
    const shown = chips();
    expect(shown.length).toBeGreaterThan(0);
    expect(shown.length).toBeLessThan(all);
    expect(new Set(shown.map((u) => u.authChain))).toEqual(new Set([protein.auth]));
    // a DNA strand picked: no zinc of its author chain, none shown
    const dna = q.models.sequence.chains(ref).find((c) => c.entity.includes('DNA'))!;
    await ok(q.commands.run('sequence.set-chains', { chains: [dna.id] }));
    expect(chips()).toEqual([]);
    await ok(q.commands.run('sequence.set-chains', { chains: [] }));
    expect(chipLabels(q)).toEqual([]);
  });

  it('a hover on an ion chip lights its zinc', async () => {
    const { q, ref } = tup;
    p = q;
    await ok(q.commands.run('sequence.set-kinds', { kinds: ['ions'] }));
    const chip = factsOf(q).units.find((u) => u.kind !== 'polymer')!;
    viewerOf(q).hover.setLocation(location({ parts: [{ system: chip.address, ranges: [0, 1] }] }), { band: true });
    await q.settle();
    const lit = q.models.hover.on('sequence').value;
    const reader = q.targets as StructTargetReader;
    expect(comps(reader.resolveLoci(lit!.target!).loci.get(ref))).toEqual(['ZN']);
  });
});

/**
 * A one-residue protein (A) and two hemes of two atoms (B, C: entities of their own, units apart) under an assembly of
 * `n` copies.
 */
function assemblyCif(n: number) {
  const cols = ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
    .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
    .map((c) => `_atom_site.${c}`);
  const oper = ['id', 'type', 'matrix[1][1]', 'matrix[1][2]', 'matrix[1][3]', 'vector[1]', 'matrix[2][1]']
    .concat(['matrix[2][2]', 'matrix[2][3]', 'vector[2]', 'matrix[3][1]', 'matrix[3][2]', 'matrix[3][3]', 'vector[3]'])
    .map((c) => `_pdbx_struct_oper_list.${c}`);
  return `${[
    'data_ASM',
    '_entry.id ASM',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    "1 polymer 'protein'",
    "2 non-polymer 'HEME'",
    "3 non-polymer 'HEME again'",
    'loop_',
    '_pdbx_struct_assembly.id',
    '_pdbx_struct_assembly.details',
    '1 author_defined_assembly',
    'loop_',
    '_pdbx_struct_assembly_gen.assembly_id',
    '_pdbx_struct_assembly_gen.oper_expression',
    '_pdbx_struct_assembly_gen.asym_id_list',
    `1 (1-${n}) A,B,C`,
    'loop_',
    ...oper,
    ...Array.from({ length: n }, (_, i) => `${i + 1} 'point symmetry operation' 1 0 0 ${i * 20} 0 1 0 0 0 0 1 0`),
    'loop_',
    ...cols,
    'ATOM 1 C CA ALA A 1 1 0.0 0.0 0.0 A 1 1',
    'HETATM 2 FE FE HEM B 2 . 3.0 0.0 0.0 A 101 1',
    'HETATM 3 C C1 HEM B 2 . 3.0 1.5 0.0 A 101 1',
    'HETATM 4 FE FE HEM C 3 . 6.0 0.0 0.0 A 102 1',
    'HETATM 5 C C1 HEM C 3 . 6.0 1.5 0.0 A 102 1',
  ].join('\n')}\n`;
}

describe('an assembly’s copies', () => {
  it('collapse into one chip a chain with its count; its hover reaches every copy', async () => {
    const q = (await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] })) as StructPluginInternals;
    p = q;
    try {
      const r = await q.api.data.loadData({ data: assemblyCif(12), format: 'mmcif' });
      if (!r.ok) throw new Error(r.message);
      const ref = (r.value as LoadResult).structures[0];
      await q.settle();
      await ok(q.commands.run('structure.set-assembly', { structure: ref, assembly: '1' }));
      expect(q.models.scene.structureData(ref)!.units.length).toBe(36);
      // `A ×12`, then a chip for each heme chain: HEM twice, so each with its chain
      expect(chipLabels(q)).toEqual(['HEM · B ×12', 'HEM · C ×12']);
      const facts = factsOf(q);
      const chip = facts.units.find((u) => u.kind !== 'polymer')!;
      const table = buildLinkTable(q.models.scene.structureData(ref)!, facts);
      const loci = lociOfTarget(
        table,
        location({ parts: [{ system: chip.address, ranges: Int32Array.from([0, 1]) }] }),
      );
      expect(loci?.elements.length).toBe(12);
    } finally {
      await q.dispose();
    }
  });
});
