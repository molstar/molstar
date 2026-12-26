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
import { type ReadonlyState, State } from '@molstar/core/reactive';
import { DensityRows } from '../views/volume/density-rows.js';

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
/** Whether the server gives its regions. */
let serves = true;
const recorded = recordingAssets((url) => {
  if (url === 'fixture:ds/x-ray/1cbs') return header;
  if (url.startsWith('fixture:ds/x-ray/1cbs/')) return serves ? densityServerCif() : undefined;
  return undefined;
});

let plugin: StructPlugin;
let structure: string;
let rows: DensityRows;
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
  rows = new DensityRows(
    {
      plugin,
      run: (id, args = {}) =>
        (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
          origin: 'person',
        }),
    },
    new State<'sigma' | 'absolute'>('sigma'),
  );
});
afterAll(async () => {
  rows?.dispose();
  await plugin?.dispose();
});

const settled = async () => {
  await plugin.settle();
  await rows.read(structure);
};
/** The Density row's eye pressed: how it ended. */
const press = () =>
  plugin.commands.transactions.edit(rows.eyeSpec(structure), !(rows.eye(structure).on as ReadonlyState<boolean>).value);
const steps = () => plugin.models.history.steps.value.length;
const sent = () => recorded.reads.filter((u) => u.startsWith('fixture:ds/x-ray/1cbs/'));

describe('Density streaming', () => {
  it('off and offered; the eye streams with the defaults; the form, the levels and the channels each one step', async () => {
    const m = new DensityModel(rows, structure);
    await settled();
    expect(m.state.value).toMatchObject({ offered: true, on: false, state: 'off' });

    // the eye: on, with the defaults (views' Density)
    let before = steps();
    expect(await press()).toMatchObject({ ok: true });
    await settled();
    expect(steps()).toBe(before + 1);
    const s = m.state.value!;
    expect(s).toMatchObject({ on: true, state: 'on', kind: 'x-ray', entry: '1cbs', view: 'auto', radius: 5 });
    expect(s.details).toEqual(['1 · 100³ cells', '2 · 200³ cells']);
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
    // a radius bounds the box around the focus: shown for Auto and Around the focus only
    const radius = form.params.radius as { hideIf?: (p: object) => boolean };
    const hidden = (view: string) => !!radius.hideIf?.({ ...form.values.value, view });
    expect(['auto', 'selection', 'camera-target', 'cell'].map(hidden)).toEqual([false, false, true, true]);
    form.set('detail', 1);
    await settled();
    expect(m.state.value).toMatchObject({ detail: 1 });
    expect(sent().at(-1)).toContain('detail=1');

    // v5's Boxify: offered while streaming around the focus, refused with nothing focused, then the box stays fixed
    expect(m.canBoxify.value).toBe(false);
    form.set('view', 'selection');
    await settled();
    expect(m.canBoxify.value).toBe(true);
    expect(await m.boxify()).toMatchObject({ ok: false, detail: { code: 'struct.volume.not-boxable' } });
    // (the box made permanent is the plugin's test: a focus's loci are the engine's)
    // Fixed box is a choice of the form: with nothing focused it is refused (said), nothing else changes
    expect(
      (m.formFor({ ...m.state.value!, view: 'box' }).params.view as { options?: [string, string][] }).options,
    ).toContainEqual(['box', 'Fixed box']);
    form.set('view', 'auto');
    await settled();
    expect(m.state.value).toMatchObject({ view: 'auto' });
    expect(m.canBoxify.value).toBe(false);

    // v5's view params, each shown for its view: auto's selection detail, around the camera its radius (of the field of
    // view) and dynamic detail, a fixed box's corners
    const shownFor = (view: string) =>
      Object.entries(form.params)
        .filter(([, p]) => !(p as { hideIf?: (v: object) => boolean }).hideIf?.({ ...form.values.value, view }))
        .map(([k]) => k);
    expect(shownFor('auto')).toEqual(['view', 'radius', 'detail', 'selectionDetail']);
    expect(shownFor('camera-target')).toEqual(['view', 'cameraRadius', 'detail', 'dynamicDetail']);
    expect(shownFor('box')).toEqual(['view', 'detail', 'bottomLeft', 'topRight']);
    form.set('selectionDetail', 1);
    await settled();
    expect(m.state.value).toMatchObject({ view: 'auto', selectionDetail: 1 });
    form.set('view', 'camera-target');
    await settled();
    const camera = m.formFor(m.state.value!);
    expect(camera.values.value).toMatchObject({ cameraRadius: 0.5, dynamicDetail: 0 });
    camera.set('cameraRadius', 0.3);
    await settled();
    camera.set('dynamicDetail', 1);
    await settled();
    expect(m.state.value).toMatchObject({ view: 'camera-target', radius: 0.3, dynamicDetail: 1 });
    form.set('view', 'auto');
    await settled();

    // a channel's params (v5's): its color, opacity, wireframe, its eye
    const channel = m.channelForm(m.state.value!.channels[0].name);
    channel.set('color', 0x112233);
    await settled();
    channel.set('on', false);
    await settled();
    expect(m.state.value!.channels[0]).toMatchObject({ color: 0x112233, on: false });

    // the eye: off, the Density row still offered
    before = steps();
    await press();
    await settled();
    expect(m.state.value).toMatchObject({ offered: true, on: false, state: 'off' });
    expect(steps()).toBe(before + 1);
  });
});

describe('Density rows: what the eye does, which read wins', () => {
  it('a failed edit while streaming is on is not a failed stream: the eye stops it, never retries', async () => {
    await rows.setStreaming({ structure });
    await settled();
    expect(rows.streamState.value.get(structure)?.on).toBe(true);
    // an edit the command refuses (an unknown view): the run fails, the stream stays
    const r = await rows.setStreaming({ structure, view: 'everywhere' });
    expect(r.ok).toBe(false);
    expect(rows.failed(structure)).toBe(false);
    expect(rows.facts(structure).value).not.toMatch(/failed/);
    const runs: object[] = [];
    const sub = plugin.events.command.subscribe((e) => void (e.id === 'volume.set-streaming' && runs.push(e.args)));
    await press();
    sub.unsubscribe();
    expect(runs).toEqual([{ structure, on: false }]);
    await settled();
  });

  it('turned back on its way: off again, nothing failed; the next press shows it', async () => {
    const on = press();
    expect(rows.facts(structure).value).toMatch(/Fetching/);
    await Promise.all([on, press()]);
    await settled();
    expect(rows.failed(structure)).toBe(false);
    expect(rows.facts(structure).value).not.toMatch(/failed/i);
    expect(rows.streamState.value.get(structure)?.on).toBe(false);
    expect((await press()).ok).toBe(true);
    expect((await press()).ok).toBe(true);
    await settled();
  });

  it('its first region fails: said on the row, Retry reads it; undone, the row is plainly off', async () => {
    serves = false;
    try {
      // (a region not read before: the engine keeps the ones it has)
      expect((await rows.setStreaming({ structure, view: 'cell' })).ok).toBe(false);
      expect(rows.failed(structure)).toBe(true);
      expect(rows.facts(structure).value).toMatch(/^failed: /);
      expect((await plugin.commands.run('history.undo')).ok).toBe(true);
      await settled();
      expect(rows.failed(structure)).toBe(false);
      expect(rows.facts(structure).value).toBe('off');
      expect((await rows.setStreaming({ structure, view: 'cell' })).ok).toBe(false);
    } finally {
      serves = true;
    }
    expect((await press()).ok).toBe(true);
    await settled();
    expect(rows.facts(structure).value).toBe('X-ray 1cbs');
    // over a drawn region: the row stays on and says which one is drawn; its menu's Retry reads the new one
    serves = false;
    const box = { min: [1, 1, 1], max: [6, 6, 6] };
    expect((await rows.setStreaming({ structure, box })).ok).toBe(false);
    expect(rows.failed(structure)).toBe(false);
    expect(rows.isBehind(structure)).toBe(true);
    expect(rows.facts(structure).value).toMatch(/^X-ray 1cbs · the region before, the new one failed: /);
    serves = true;
    await rows.rereading(structure).run?.();
    await settled();
    expect(rows.facts(structure).value).toBe('X-ray 1cbs');
    expect((await press()).ok).toBe(true);
    await settled();
  });

  it('reads answered out of order: the latest asked wins', async () => {
    const commands = plugin.commands as unknown as { run: (id: string, args: object) => Promise<unknown> };
    const real = commands.run.bind(plugin.commands);
    const held: (() => void)[] = [];
    // the first read held until the second answered
    let n = 0;
    commands.run = async (id, args) => {
      const r = await real(id, args);
      if (id === 'volume.get-streaming' && n++ === 0) {
        await new Promise<void>((go) => held.push(go));
        return { ...(r as object), value: { ...(r as { value: object }).value, server: 'stale' } };
      }
      return r;
    };
    try {
      const first = rows.read(structure);
      await rows.read(structure);
      held[0]();
      await first;
      expect(rows.streamState.value.get(structure)?.server).toBe('fixture:ds');
    } finally {
      commands.run = real;
    }
  });
});
