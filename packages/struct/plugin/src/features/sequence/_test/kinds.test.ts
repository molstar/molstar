/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's kinds (plugin › Sequence, Band, Kinds) on 1CBS (one protein chain, its retinoic acid, its water): the
// ligands a chip each by default, each kind a step of `sequence.set-kinds`, v5's Everything every kind; a chip lights
// and selects its ligand's atoms as a residue's cell does its residue.

import { readFileSync } from 'node:fs';
import type { Node } from '@molstar/core/repr/tree';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties } from '@molstar/model/model/structure/structure/properties';
import { location, type SeqViewer, structureFacts } from '@molstar/seq-viewer/headless';
import { afterEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import type { StructTargetReader } from '../../../selection/reader.js';
import { testStructPlugin } from '../../../testing.js';
import { Focus } from '../../focus/index.js';
import { Hover } from '../../hover/index.js';
import { Selection } from '../../selection/index.js';
import { bandKinds } from '../band.js';
import { DescribedComplex } from '../describe.js';
import { Sequence } from '../index.js';

const Examples = new URL('../../../../../../../data/examples/', import.meta.url);

let p: StructPluginInternals | undefined;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function make() {
  p = (await testStructPlugin({ features: [Selection, Focus, Hover, Sequence] })) as StructPluginInternals;
  const bytes = new Uint8Array(readFileSync(new URL('1cbs_full.bcif', Examples)));
  const r = await p.commands.run('data.load-files', { files: [{ name: '1cbs_full.bcif', bytes }] });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  return { q: p, ref: (r.value as LoadResult).structures[0] };
}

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

  it('set-kinds: one step, the kinds in their order; the same again no step; undo; an unknown kind refused', async () => {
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
    const model = q.models.sequence as unknown as {
      setBands(b: ReadonlyMap<string, object>): void;
      redescribe(ref: string): Promise<void>;
    };
    model.setBands(new Map([[ref, { ...band, everything: true }]]));
    await model.redescribe(ref);
    await q.settle();
    expect(bandKinds(q.models.sequence.band(ref))).toEqual(['ligands', 'ions', 'water', 'sugars']);
    expect(classes(q)).toEqual(['ligand', 'water']);
    await ok(q.commands.run('sequence.set-kinds', { kinds: ['ligands'] }));
    expect(q.models.sequence.band(ref).everything).toBeUndefined();
    expect(classes(q)).toEqual(['ligand']);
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
