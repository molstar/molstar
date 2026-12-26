/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../../plugin.js';
import { ccp4Map, testStructPlugin } from '../../../testing.js';
import { Volume } from '../index.js';

// A cell that fails in a run fails the run; one in error before it is no reason to take a run back (plugin › Reporting ›
// Errors). A direct volume with no canvas is the picture that fails.

let p: StructPluginInternals;
let volume: string;
let picture: string;
const run = (id: string, args: object) => p.commands.run(id as never, args as never);
const cell = (ref: string) => p.host.engine.state.data.cells.get(ref)!;
/** Written with no check, as a command that knows nothing of the picture's cell would. */
const breakPicture = (ref = picture) =>
  p.host.engine
    .build()
    .to(ref)
    .update((old: any) => ({ ...old, type: { name: 'direct-volume', params: {} } }))
    .commit();
const matrix = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 5, 0, 0, 1];

/** A command that breaks the picture and says it changed it. */
const Breaks = {
  id: 'breaks',
  title: 'Breaks',
  commands: () => [
    {
      id: 'test.break',
      title: 'Break',
      effect: 'commit',
      run: async () => {
        await breakPicture();
        return { changed: true };
      },
    },
  ],
};

beforeEach(async () => {
  p = (await testStructPlugin({ features: [Volume, Breaks] } as never)) as StructPluginInternals;
  const map = await p.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
  if (!map.ok) throw new Error(map.message);
  volume = map.value!.made.find((m) => m.kind === 'volume')!.ref;
  picture = map.value!.made.find((m) => m.kind === 'volume-representation')!.ref;
});
afterEach(() => p?.dispose());

const moved = () =>
  [...p.host.engine.state.data.cells.values()].some(
    (c) => (c.params?.values as any)?.transform?.params?.data?.[12] === 5 && c.status === 'ok',
  );

it('a picture in error before does not take back the edits after it', async () => {
  await breakPicture();
  expect(cell(picture).status).toBe('error');
  expect(await run('volume.transform', { ref: volume, matrix })).toMatchObject({ ok: true });
  expect(moved()).toBe(true);
  expect(cell(picture).status).toBe('error');
  // a group too
  const second = await p.commands.group('Two', async (g) => {
    const r = await g.run('volume.add-representation' as never, { volume, type: 'slice' } as never);
    expect(r.ok).toBe(true);
  });
  expect(second).toMatchObject({ ok: true });
  expect(
    [...p.host.engine.state.data.cells.values()].filter((c) => c.transform.parent === cell(picture).transform.parent),
  ).toHaveLength(2);
});

describe('a cell a run made fail without looking at it', () => {
  it('fails the run by its name, all of it taken back, no step', async () => {
    const steps = p.models.history.steps.value.length;
    const r = await run('test.break', {});
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.properties.failed' } });
    expect(r.message).toMatch(/^".+" failed: .*needs a canvas/);
    expect(cell(picture).status).toBe('ok');
    expect(p.models.history.steps.value).toHaveLength(steps);
  });

  it('fails a group the same', async () => {
    const steps = p.models.history.steps.value.length;
    const r = await p.commands.group('Broken', async () => {
      await breakPicture();
    });
    expect(r).toMatchObject({ ok: false });
    expect(r.message).toMatch(/needs a canvas/);
    expect(cell(picture).status).toBe('ok');
    expect(p.models.history.steps.value).toHaveLength(steps);
  });
});
