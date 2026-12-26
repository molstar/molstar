/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is selected, focused and lit follows a structure while it is the same one; another entry under its ref ends it
// (plugin › Selection, Structures change; Focus; Channels). No DOM.

import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { assemblyCif } from '../../features/sequence/_test/copies.js';
import type { LoadResult } from '../../load/types.js';
import type { StructPluginInternals } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { testStructPlugin } from '../../testing.js';
import { fakeFont } from './font.js';

beforeAll(fakeFont);
afterAll(() => {
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

let p: StructPluginInternals | undefined;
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
/** One chain in two models. */
function cif() {
  const one = assemblyCif(2, 40);
  const atoms = one.split('\n').filter((l) => l.startsWith('ATOM'));
  return `${one}${atoms.map((l, i) => l.replace(/^ATOM \d+/, `ATOM ${41 + i}`).replace(/ 1$/, ' 2')).join('\n')}\n`;
}

/** Residues selected, focused, hovered, lit and marked, two measured. */
async function made() {
  p = (await testStructPlugin({
    features: DefaultStructPluginSpec().features!,
    replace: true,
  })) as StructPluginInternals;
  const structure = ((await run('data.load-data', { data: cif(), format: 'mmcif' })) as LoadResult).structures[0];
  const at = (address: string) => ({ structures: [structure], select: { address } });
  await run('selection.set', { target: at('A:9') });
  await run('selection.set', { target: at('A:5-8') });
  await run('focus.set', { target: at('A:20') });
  await run('hover.set', { target: at('A:21'), surface: 'command' });
  await run('highlight.set', { channel: 'search', target: at('A:22') });
  await run('highlight.mark', { owner: 'tests', target: at('A:23') });
  await run('measurement.add-distance', { a: at('A:5'), b: at('A:8') });
  return structure;
}
const state = () => {
  const { selection, focus, hover, highlight } = p!.models;
  return {
    selected: selection.parts.value.size,
    previous: selection.previous.value.length,
    focused: !!focus.state,
    lost: !!focus.lost,
    hovered: !!hover.current.value,
    lit: highlight.channels.value.has('search'),
    marked: highlight.marks.value.size,
  };
};
/** The structure's data cell updated: what an app that loads the next entry in place does. */
async function replace(text: string) {
  const { data } = p!.host.engine.state;
  const raw = [...data.cells.values()].find((c) => typeof (c.transform.params as any)?.data === 'string')!;
  const params = { ...(raw.transform.params as object), data: text };
  await p!.host.engine.runTask(data.updateTree(data.build().to(raw.transform.ref).update(params)));
  await p!.settle();
}

describe('a structure changed under its ref', () => {
  const All = { selected: 1, previous: 1, focused: true, lost: false, hovered: true, lit: true, marked: 1 };

  it('another entry: nothing of the one before is selected, focused or lit in it', async () => {
    const structure = await made();
    expect(state()).toEqual(All);
    await replace(cif().replaceAll('ASM', 'BSM').replaceAll('ALA', 'GLY'));
    expect(p!.models.scene.structureData(structure)?.model.entryId).toBe('BSM');
    expect(state()).toEqual({
      selected: 0,
      previous: 0,
      focused: false,
      lost: false,
      hovered: false,
      lit: false,
      marked: 0,
    });
  });

  const other = () => cif().replaceAll('ASM', 'BSM').replaceAll('ALA', 'GLY');
  /** The measurement as read, and whether it is drawn. */
  const measured = async () => {
    const [{ ref, value, points, madeOn }] = await run('measurement.list');
    const { repr } = (p!.host.engine.state.data.cells.get(ref)!.obj as any).data;
    return { value, points: points.length, madeOn, drawn: repr.state.visible };
  };
  const Here = { value: expect.stringMatching(/^11\.40/), points: 2, madeOn: undefined, drawn: true };
  const Elsewhere = { value: undefined, points: 0, madeOn: 'ASM', drawn: false };

  it('another entry: a measurement measures nothing in it, and is back with its own structure', async () => {
    const structure = await made();
    expect(await measured()).toEqual(Here);
    await replace(other());
    expect(await measured()).toEqual(Elsewhere);
    // its eye does not draw it there
    const [{ ref }] = await run('measurement.list');
    await run('measurement.set-visibility', { ref, visible: false });
    await run('measurement.set-visibility', { ref, visible: true });
    expect(await measured()).toEqual(Elsewhere);
    // the same atoms measured in the entry there are another measurement
    const at = (address: string) => ({ structures: [structure], select: { address } });
    await run('measurement.add-distance', { a: at('A:5'), b: at('A:8') });
    const both = async () => (await run('measurement.list')).map((m: any) => m.madeOn);
    expect(await both()).toEqual(['ASM', undefined]);
    await replace(cif());
    expect(await both()).toEqual([undefined, 'BSM']);
    expect(await measured()).toEqual(Here);
  });

  it('a session saved over another entry keeps which one a measurement was made on', async () => {
    await made();
    await replace(other());
    const { bytes } = await run('session.save');
    await run('session.clear', { confirm: true });
    await run('session.open', { data: bytes });
    expect(await measured()).toEqual(Elsewhere);
    await replace(cif());
    expect(await measured()).toEqual(Here);
  });

  it('"Focus again" offers none of another entry, and those of its own once it is back', async () => {
    const structure = await made();
    await replace(other());
    expect(await run('focus.history')).toEqual([]);
    expect((await p!.commands.run('focus.again')).ok).toBe(false);
    await run('focus.set', { target: { structures: [structure], select: { address: 'A:20' } } });
    expect(await run('focus.history')).toHaveLength(1);
    await replace(cif());
    expect(await run('focus.history')).toHaveLength(1);
    await run('focus.again');
    expect(p!.models.focus.state?.structures).toEqual([structure]);
  });

  const Same: Record<string, (structure: string) => Promise<unknown>> = {
    'another model': (structure) => run('structure.set-model', { structure, model: 1 }),
    'another assembly': (structure) => run('structure.set-assembly', { structure, assembly: 'model' }),
    'the file read again': () => replace(`${cif()}\n`),
  };
  for (const [name, change] of Object.entries(Same))
    it(`${name}: the same structure, all of it kept (a focus for "Focus again")`, async () => {
      await change(await made());
      expect(state()).toEqual({ ...All, focused: false, lost: true });
      expect(await measured()).toEqual(Here);
      expect(await run('focus.history')).toHaveLength(1);
    });
});
