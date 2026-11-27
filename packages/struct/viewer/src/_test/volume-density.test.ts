/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { densityServerCif, recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { DensityModel } from '../views/volume/volume-inspector.js';
import { VolumeRows } from '../views/volume/volume-rows.js';

// A structure's Density (viewer › Volume › Density), headless, over a recorded density server (no network): the eye on
// and off, the defaults (2Fo-Fc at 1.5 σ, Fo-Fc at ±3 σ, green and red), the form (view, radius, detail), each
// channel's levels (a drag one run at its release, negative ones below the mean) and v5's channel params.

/** The server's header for 1CBS, then its density for any box or the cell (the recorded stream). */
const header = JSON.stringify({
  formatVersion: '1.0.0',
  axisOrder: [0, 1, 2],
  origin: [0, 0, 0],
  dimensions: [1, 1, 1],
  spacegroup: { number: 1, size: [16, 16, 16], angles: [90, 90, 90], isPeriodic: false },
  channels: ['2FO-FC', 'FO-FC'],
  valueType: 'float32',
  blockSize: 96,
  sampling: [
    {
      byteOffset: 0,
      rate: 1,
      sampleCount: [9, 9, 9],
      valuesInfo: [
        { mean: 0, min: -1, max: 1, sigma: 0.25 },
        { mean: 0, min: -1, max: 1, sigma: 0.25 },
      ],
    },
  ],
  availablePrecisions: [
    { precision: 0, maxVoxels: 1_000_000 },
    { precision: 1, maxVoxels: 8_000_000 },
  ],
  isAvailable: true,
});
const recorded = recordingAssets((url) => {
  if (url === 'fixture:ds/x-ray/1cbs') return header;
  if (url.startsWith('fixture:ds/x-ray/1cbs/')) return densityServerCif();
  return undefined;
});

let plugin: StructPlugin;
let structure: string;
let rows: VolumeRows;
beforeAll(async () => {
  plugin = await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
    config: { volume: { streaming: { server: 'fixture:ds' } } },
    assets: recorded,
  });
  const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
  const r = await plugin.api.data.loadData({ data: cif, format: 'mmcif' }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  structure = r.value!.structures[0];
  await plugin.settle();
  rows = new VolumeRows({
    plugin,
    run: (id, args = {}) =>
      (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
        origin: 'person',
      }),
  });
});
afterAll(async () => {
  rows?.dispose();
  await plugin?.dispose();
});

const settled = async () => {
  await plugin.settle();
  await rows.read(structure);
};
const steps = () => plugin.models.history.steps.value.length;
const sent = () => recorded.reads.filter((u) => u.startsWith('fixture:ds/x-ray/1cbs/'));

describe('Density streaming', () => {
  it('off and offered; the eye streams with the defaults; the form, the levels and the channels each one step', async () => {
    const m = new DensityModel(rows, structure);
    await settled();
    expect(m.state.value).toMatchObject({ offered: true, on: false, state: 'off' });

    // the eye: on, with the defaults (views' Density)
    let before = steps();
    expect(await m.toggle()).toMatchObject({ ok: true });
    await settled();
    expect(steps()).toBe(before + 1);
    const s = m.state.value!;
    expect(s).toMatchObject({ on: true, state: 'on', kind: 'x-ray', entry: '1cbs', view: 'auto', radius: 5 });
    expect(s.details).toEqual(['1 [ 100³ cells ]', '2 [ 200³ cells ]']);
    expect(s.channels.map((c) => [c.label, c.level, c.on])).toEqual([
      ['2Fo-Fc', 1.5, true],
      ['Fo-Fc(+ve)', 3, true],
      ['Fo-Fc(−ve)', -3, true],
    ]);
    expect(s.channels.slice(1).map((c) => c.color)).toEqual([0x33bb33, 0xbb3333]);

    // the channels by their histogram: 2Fo-Fc's one level; Fo-Fc's two, the negative one below the mean (EC-115)
    const groups = m.groups.value;
    expect(groups.map((g) => [g.label, g.channels.length])).toEqual([
      ['2Fo-Fc', 1],
      ['Fo-Fc', 2],
    ]);
    const fofc = m.levelsOf(groups[1]).value;
    expect(fofc.map((l) => l.value)).toEqual([0.75, -0.75]);

    // a drag of a level: shown at once, one run at the release (one step, one request)
    before = steps();
    m.moveLevel('fo-fc(+ve)', 0.8);
    m.moveLevel('fo-fc(+ve)', 0.9);
    expect(m.levelsOf(groups[1]).value[0].value).toBe(0.9);
    await m.commitLevels(groups[1]);
    await settled();
    expect(steps()).toBe(before + 1);
    expect(m.state.value!.channels[1].level).toBeCloseTo(3.6, 5);

    // the form: the radius (Å), the detail by the server's words
    const form = m.formFor(m.state.value!);
    form.set('radius', 8);
    await settled();
    expect(m.state.value).toMatchObject({ radius: 8 });
    form.set('detail', 1);
    await settled();
    expect(m.state.value).toMatchObject({ detail: 1 });
    expect(sent().at(-1)).toContain('detail=1');

    // a channel's params (v5's): its color, opacity, wireframe, its eye
    const channel = m.channelForm(m.state.value!.channels[0]);
    channel.set('color', 0x112233);
    await settled();
    channel.set('on', false);
    await settled();
    expect(m.state.value!.channels[0]).toMatchObject({ color: 0x112233, on: false });

    // the eye: off, the Density row still offered
    before = steps();
    await m.toggle();
    await settled();
    expect(m.state.value).toMatchObject({ offered: true, on: false, state: 'off' });
    expect(steps()).toBe(before + 1);
  });
});
