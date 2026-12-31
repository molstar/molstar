/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Volume, volumeCommands } from '../index.js';
import { ccp4Map } from './fixtures.js';

// What the viewer's volume rows and inspectors read and run (plugin › Volumes): the rows' summaries in
// `plugin.models.volumes`, a param set by its path (one step a gesture), and the Density row's read.

let p: StructPluginInternals;
beforeAll(async () => {
  p = (await testStructPlugin({ features: [Volume] })) as StructPluginInternals;
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.commands.run('session.clear', { confirm: true });
  await p.settle();
});

async function value<T>(r: Promise<{ ok: boolean; value?: unknown; message?: string }>) {
  const out = await r;
  if (!out.ok) throw new Error(out.message);
  return out.value as T;
}
const steps = () => p.models.history.steps.value.length;
const load = () => value<LoadResult>(p.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }));
const reprOf = (r: LoadResult) => r.made.find((m) => m.kind === 'volume-representation')!.ref;
type Params = { type: { name: string; params: Record<string, unknown> }; colorTheme: { name: string } };
const params = (ref: string) => p.host.engine.state.data.cells.get(ref)!.transform.params as Params;

describe('plugin.models.volumes: what a row shows', () => {
  it('a map: its grid and voxel size; each representation: its type, level, color and eye, following edits', async () => {
    const r = await load();
    const [v] = p.models.volumes.value;
    expect(v.grid).toEqual([9, 9, 9]);
    expect(v.voxelSize).toBeGreaterThan(0);
    expect(v.levels).toHaveLength(1);
    const level = v.levels[0];
    expect(level).toMatchObject({ ref: reprOf(r), type: 'isosurface', visible: true, level: { sigma: true } });
    expect(level.level!.value).toBeCloseTo(v.stats.mean + 1.5 * v.stats.sigma, 6);
    await value(p.api.volume.setIsovalue({ ref: reprOf(r), value: 0.25, unit: 'absolute' }));
    await value(p.api.scene.setVisibility({ node: reprOf(r), visible: false }));
    await p.settle();
    expect(p.models.volumes.value[0].levels[0]).toMatchObject({
      level: { value: 0.25, sigma: false },
      visible: false,
    });
  });
});

describe('volume.set-representation by path', () => {
  it('one param by its path; a gesture’s runs are one step; the same value again is no step', async () => {
    const r = await load();
    const ref = reprOf(r);
    const before = steps();
    const run = (value: unknown) =>
      p.commands.run(
        'volume.set-representation',
        { ref, path: 'type.params.alpha', value },
        { origin: 'person', gesture: 'drag-1' },
      );
    await run(0.8);
    await run(0.5);
    await run(0.3);
    expect(params(ref).type.params.alpha).toBe(0.3);
    expect(steps()).toBe(before + 1);
    const again = await p.commands.run('volume.set-representation', { ref, path: 'type.params.alpha', value: 0.3 });
    expect(again).toMatchObject({ ok: true, result: { changed: false } });
    // a type by its name: the new type's defaults (the inspector carries what both have, by `path: 'type'`)
    await value(p.commands.run('volume.set-representation', { ref, path: 'type.name', value: 'slice' }));
    expect(params(ref).type.name).toBe('slice');
    expect(p.models.volumes.value[0].levels[0].type).toBe('slice');
    // a theme by its name
    await value(p.commands.run('volume.set-representation', { ref, path: 'colorTheme.name', value: 'volume-value' }));
    expect(params(ref).colorTheme.name).toBe('volume-value');
    expect(p.models.volumes.value[0].levels[0].color).toBeUndefined();
  });
});

describe('volume.get-streaming', () => {
  it('a structure with no density map: not offered, off', async () => {
    const { readFileSync } = await import('node:fs');
    const examples = new URL('../../../../../../../data/examples/', import.meta.url);
    const loaded = await value<LoadResult>(
      p.api.data.loadData({ data: readFileSync(new URL('test.gro', examples), 'utf8'), format: 'gro' }),
    );
    const s = await value<{ offered: boolean; on: boolean; state: string; channels: unknown[] }>(
      p.commands.run('volume.get-streaming', { structure: loaded.structures[0] }) as never,
    );
    expect(s).toMatchObject({ offered: false, on: false, state: 'off', channels: [] });
  });

  it('a structure gone while the read is on its way: off, no error; one that never was: an error', async () => {
    const structure = 'gone-meanwhile';
    let node: object | undefined = { id: structure, kind: 'structure' };
    const ctx = { config: p.config, models: { scene: { get: () => node } } };
    const def = volumeCommands(ctx as never).find((c) => c.id === 'volume.get-streaming')!;
    const read = def.run({ structure }, {} as never, new AbortController().signal, {});
    node = undefined;
    expect((await read)?.data).toMatchObject({ structure, offered: false, on: false, state: 'off' });
    const never = await p.commands.run('volume.get-streaming', { structure });
    expect(never).toMatchObject({ ok: false, code: 'not-found' });
  });
});
