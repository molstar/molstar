/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Atoms are known by name in what stands under their structure's ref (plugin › Selection, Structures change;
// Measurements, Another entry): the same entry without some residues or hydrogens, another model, another assembly.
// Each keeps its own atoms at their new indices, or has none; never others. No DOM.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties } from '@molstar/model/model/structure/structure/properties';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { LoadResult } from '../../load/types.js';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { entryNameOf } from '../identity.js';
import { fakeFont } from './font.js';
import { Backwards, Fusion, type NumberedChain, type NumberedEntry, numberedCif } from './numbered.js';

beforeAll(fakeFont);
afterAll(() => {
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

let p: StructPluginInternals | undefined;
let structure: string;
afterEach(async () => {
  await p?.dispose();
  p = undefined;
});

async function run(id: string, args: object = {}) {
  const r = await p!.commands.run(id as never, args as never);
  if (!r.ok) throw new Error(`${id}: ${r.message}`);
  await p!.settle();
  return r.value as any;
}
const at = (address: string) => ({ structures: [structure], select: { address } });
async function load(entry: NumberedEntry) {
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features!,
    replace: true,
  })) as StructPluginInternals;
  const r = (await run('data.load-data', { data: numberedCif(entry), format: 'mmcif' })) as LoadResult;
  structure = r.structures[0];
}
/** The structure's data cell updated: what an app that loads another file in place does. */
async function replace(entry: NumberedEntry) {
  const { data } = p!.host.engine.state;
  const raw = [...data.cells.values()].find((c) => typeof (c.transform.params as any)?.data === 'string')!;
  const params = { ...(raw.transform.params as object), data: numberedCif(entry) };
  await p!.host.engine.runTask(data.updateTree(data.build().to(raw.transform.ref).update(params)));
  await p!.settle();
}
const measured = async () => {
  const [{ ref, value, points, madeOn, why }] = await run('measurement.list');
  const { cells } = p!.host.engine.state.data;
  const cell = cells.get(ref)!;
  // the atoms the engine draws it at
  const drawn = (cells.get(cell.transform.parent)!.obj as any).data.map((e: { loci: StructureElement.Loci }) =>
    atomsOf(e.loci).join(),
  );
  const { visible } = (cell.obj as any).data.repr.state;
  return { value: value?.normalize('NFKC'), points: points.map((x: any) => x.name), madeOn, why, visible, drawn };
};
/** Each atom as its place in the sequence and its name ("9.CA"). */
function atomsOf(loci: StructureElement.Loci): string[] {
  const out: string[] = [];
  StructureElement.Loci.forEachLocation(loci, (l) => {
    out.push(`${StructureProperties.residue.label_seq_id(l)}.${StructureProperties.atom.label_atom_id(l)}`);
  });
  return out;
}

const Chain: NumberedChain = { label: 'A', residues: 20 };
const Whole: NumberedEntry = { chains: [Chain] };
const Kept = {
  value: '11.40 Å',
  points: ['CA · ALA 9 · A', 'CA · ALA 12 · A'],
  visible: true,
  drawn: ['9.CA', '12.CA'],
};
const Gone = { value: undefined, points: [], visible: false, madeOn: 'NUM' };

describe('a measurement', () => {
  const made = async (entry: NumberedEntry = Whole) => {
    await load(entry);
    await run('measurement.add-distance', { a: at('A:9.CA'), b: at('A:12.CA') });
    expect(await measured()).toMatchObject(Kept);
  };

  it('the same entry without some residues, or atoms: on its own atoms', async () => {
    await made();
    await replace({ chains: [{ ...Chain, without: [2, 3] }] });
    expect(await measured()).toMatchObject(Kept);
    await replace({ chains: [{ ...Chain, atoms: ['CA', 'C'] }] });
    expect(await measured()).toMatchObject(Kept);
    await replace(Whole);
    expect(await measured()).toMatchObject(Kept);
  });

  it('a point not there, or another component: measured nowhere, with why; back with it', async () => {
    await made();
    await replace({ chains: [{ ...Chain, without: [12] }] });
    expect(await measured()).toMatchObject({ ...Gone, why: 'ALA 12 · A is not in the structure' });
    await replace({ chains: [{ ...Chain, atoms: ['N', 'C'] }] });
    expect(await measured()).toMatchObject({ ...Gone, why: 'CA · ALA 9 · A is not in the structure' });
    await replace({ chains: [{ ...Chain, comp: (i) => (i === 12 ? 'GLY' : 'ALA') }] });
    expect(await measured()).toMatchObject({ ...Gone, why: 'ALA 12 · A is GLY in the structure' });
    await replace({ id: 'OTHER', chains: [Chain] });
    expect(await measured()).toMatchObject({ ...Gone, why: 'made on NUM' });
    await replace(Whole);
    expect(await measured()).toMatchObject(Kept);
  });

  it('another model with fewer residues; its undo', async () => {
    await made({
      chains: [Chain],
      models: [[Chain], [{ ...Chain, without: [1, 2, 3] }], [{ ...Chain, without: [9] }]],
    });
    await run('structure.set-model', { structure, model: 1 });
    expect(await measured()).toMatchObject(Kept);
    await run('structure.set-model', { structure, model: 2 });
    expect(await measured()).toMatchObject(Gone);
    await run('history.undo');
    await run('history.undo');
    expect(await measured()).toMatchObject(Kept);
  });

  it('another assembly: a copy it has not is measured nowhere, atoms of one copy stay', async () => {
    const assemblies = { 1: [1, 2], 2: [2], 3: [3, 2] };
    await load({ chains: [Chain], assemblies });
    const copy = (n: string) => at(`A (${n}):9.CA`);
    await run('structure.set-assembly', { structure, assembly: '1' });
    await run('measurement.add-distance', { a: copy('ASM-1'), b: copy('ASM-2') });
    expect(await measured()).toMatchObject({ value: '50.00 Å' });
    await run('structure.set-assembly', { structure, assembly: '3' });
    expect(await measured()).toMatchObject({ ...Gone, why: expect.stringMatching(/ASM-1\) is not in the structure/) });
    await run('structure.set-assembly', { structure, assembly: 'model' });
    expect(await measured()).toMatchObject(Gone);
    await run('structure.set-assembly', { structure, assembly: '1' });
    expect(await measured()).toMatchObject({ value: '50.00 Å' });
    await run('measurement.remove', { ref: (await run('measurement.list'))[0].ref });
    await run('measurement.add-distance', { a: at('A (ASM-1):9.CA'), b: at('A (ASM-1):12.CA') });
    await run('structure.set-assembly', { structure, assembly: '2' });
    expect(await measured()).toMatchObject({ value: '11.40 Å', visible: true });
  });

  it('saved over fewer residues: the same atoms in the session opened', async () => {
    await made();
    await replace({ chains: [{ ...Chain, without: [12] }] });
    const { bytes } = await run('session.save');
    await run('session.clear', { confirm: true });
    await run('session.open', { data: bytes });
    expect(await measured()).toMatchObject(Gone);
    await replace({ chains: [{ ...Chain, without: [1] }] });
    expect(await measured()).toMatchObject(Kept);
  });

  it('frames of the same atoms: nothing found again, nothing written', async () => {
    await made({ chains: [Chain], models: [[Chain], [{ ...Chain, y: 3 }], [{ ...Chain, y: 6 }]] });
    const { engine } = p!.host;
    const track = vi.spyOn(engine.pendingWork, 'track');
    for (const model of [1, 2, 0]) await run('structure.set-model', { structure, model });
    expect(track.mock.calls.filter(([, label]) => label === 'measured atoms')).toEqual([]);
    expect(await measured()).toMatchObject(Kept);
  });
});

it('a file without an id is named as it is; data given with no name has none', async () => {
  const pdb = (n: number) =>
    [1, 2, 3]
      .map(
        (i) =>
          `ATOM  ${`${i}`.padStart(5)}  CA  ALA A${`${i + n}`.padStart(4)}    ${`${i}.000`.padStart(8)}   0.000   0.000  1.00  0.00           C`,
      )
      .join('\n');
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features!,
    replace: true,
  })) as StructPluginInternals;
  const bytes = new TextEncoder().encode(pdb(0));
  await run('data.load-files', { files: [{ name: 'Model-3.pdb', bytes }] });
  await run('data.load-data', { data: pdb(0), format: 'pdb' });
  const names = p.models.scene.roots.value.map((r) => entryNameOf(p!.models.scene.structureData(r.id)!));
  expect(names).toEqual(['Model-3.pdb', 'another structure']);
});

describe('a selection over an assembly switch', () => {
  const residues = () => p!.models.selection.summary.value.count.residues;
  const seqs = () =>
    [...p!.models.selection.parts.value.values()].flatMap((l) => [
      ...new Set(atomsOf(l).map((a) => Number(a.split('.')[0]))),
    ]);
  const assemblies = { 1: [1, 2] };

  it.each([
    ['a fusion’s repeated numbers', Fusion, 'label:A:1-6', [1, 2, 3, 4, 5, 6]],
    ['numbers that run backwards', Backwards, 'label:A:4-9', [4, 5, 6, 7, 8, 9]],
  ])('%s: the residues selected, no others', async (_, chain, target, kept) => {
    await load({ chains: [chain], assemblies });
    await run('structure.set-assembly', { structure, assembly: '1' });
    await run('selection.set', { target });
    expect(residues()).toBe(12);
    await run('structure.set-assembly', { structure, assembly: 'model' });
    expect(seqs()).toEqual(kept);
  });

  it('the same entry without some of them: those there', async () => {
    await load(Whole);
    await run('selection.set', { target: 'A:5-8' });
    await replace({ chains: [{ ...Chain, without: [1, 6] }] });
    expect(seqs()).toEqual([5, 7, 8]);
  });

  it('a focus, a hover and a mark by their exact atoms: the same atoms', async () => {
    await load({ chains: [Fusion], assemblies });
    await run('structure.set-assembly', { structure, assembly: 'model' });
    const exact = await run('selection.set', { target: 'label:A:3' }).then(() => p!.models.selection.asTarget());
    await run('focus.set', { target: exact });
    await run('hover.set', { target: exact, surface: 'command' });
    await run('highlight.set', { channel: 'search', target: exact });
    await run('highlight.mark', { owner: 'tests', target: exact });
    await replace({ chains: [{ ...Fusion, without: [1] }], assemblies });
    const { hover, highlight } = p!.models;
    const count = (t: any) => p!.targets.resolve(t).count.residues;
    expect(count(hover.current.value!.target)).toBe(1);
    expect(count(highlight.channels.value.get('search'))).toBe(1);
    expect(count(highlight.marks.value.get('tests')![0].target)).toBe(1);
    expect((await run('focus.history')).map(count)).toEqual([1]);
    // gone with its residue; the recent focus is back with it
    await replace({ chains: [{ ...Fusion, without: [3] }], assemblies });
    expect(hover.current.value).toBeUndefined();
    expect(highlight.channels.value.has('search') || highlight.marks.value.has('tests')).toBe(false);
    expect(await run('focus.history')).toEqual([]);
    await replace({ chains: [Fusion], assemblies });
    expect((await run('focus.history')).map(count)).toEqual([1]);
    await run('focus.again');
    expect(p!.models.focus.current.value!.label).toBe('ALA 3 · Chain A');
  });
});
