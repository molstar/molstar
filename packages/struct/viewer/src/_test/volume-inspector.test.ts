/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Transaction } from '@molstar/ui/commands/transactions';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { ccp4Map } from '@molstar/struct-plugin/testing';
import { type NodeInspector, SceneInspectorModel } from '../views/scene/scene-inspector.js';
import { VolumeReprModel } from '../views/volume/volume-inspector.js';
import { VolumeRows } from '../views/volume/volume-rows.js';
import { defaultPlugin } from './fixture.js';

// A volume representation's inspector (viewer › Volume › Inspector), headless over a real plugin: the quick section
// (Show as with its icons' types, EC-38; the swatches; Opacity), a slice's Axis and Position, the level over the
// histogram (its marker, the volume's other levels quiet, σ | map units, the field, the color), a direct volume's
// transfer function; each edit one undo step.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
});
afterAll(async () => {
  await plugin?.dispose();
});

let model: SceneInspectorModel | undefined;
let rows: VolumeRows | undefined;
let repr: VolumeReprModel | undefined;
const picked = new State<string | undefined>(undefined);
afterEach(async () => {
  repr?.dispose();
  model?.dispose();
  repr = model = rows = undefined;
  picked.set(undefined);
  await plugin.commands.run('session.clear', { confirm: true });
  await plugin.settle();
});

const run = (id: string, args: object = {}, options?: { gesture?: string }) =>
  (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<never> }).run(id, args, {
    origin: 'person',
    ...options,
  });
const steps = () => plugin.models.history.steps.value.length;
type Params = { type: { name: string; params: Record<string, unknown> }; colorTheme: { name: string; params: any } };
const params = (ref: string) =>
  (
    plugin as unknown as { host: { engine: { state: { data: { cells: Map<string, any> } } } } }
  ).host.engine.state.data.cells.get(ref)!.transform.params as Params;

async function settled() {
  await plugin.settle();
  for (let k = 0; k < 4; k++) await model?.reading;
  await plugin.settle();
}

/** A map with an isosurface, and a second representation; the first picked. */
async function open(extra?: string) {
  const r = await plugin.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  const made = r.value!.made;
  const volume = made.find((m) => m.kind === 'volume')!.ref;
  const ref = made.find((m) => m.kind === 'volume-representation')!.ref;
  if (extra) await run('volume.add-representation', { volume, type: extra });
  await plugin.settle();
  rows = new VolumeRows({ plugin, run }, new State<'sigma' | 'absolute'>('sigma'));
  model = new SceneInspectorModel({ plugin, run }, picked);
  picked.set(ref);
  await settled();
  const i = model.current.value as NodeInspector;
  repr = new VolumeReprModel(i, rows, run);
  return { i, ref, volume, m: repr };
}

describe('the quick section', () => {
  it('Show as: the volume types with icons; the swatches; Opacity; a type change is one step, in place (EC-38)', async () => {
    const { i, ref } = await open();
    expect(i.kind).toBe('Representation');
    expect(i.types.map((t) => t.value)).toEqual(['isosurface', 'direct-volume', 'slice', 'dot']);
    expect(i.type.value).toBe('isosurface');
    await settled();
    const swatches = i.swatches.value;
    expect(swatches.map((s) => s.value)).toEqual(['uniform', 'volume-value']);
    // a theme by value painted from its color list (no structure to paint from)
    expect(swatches[1].colors.length).toBeGreaterThan(1);
    const form = i.form!;
    const before = steps();
    i.setType('slice');
    await settled();
    expect(params(ref).type.name).toBe('slice');
    expect(i.form).toBe(form);
    expect(steps()).toBe(before + 1);
    // opacity: the quick form, its value in %
    i.quick.value!.set('opacity', 40);
    await settled();
    expect(params(ref).type.params.alpha).toBeCloseTo(0.4, 5);
    expect(steps()).toBe(before + 2);
  });
});

describe("a slice's plane", () => {
  it('Axis and Position, grid mode: each change one step, the same place along another axis', async () => {
    const { i, ref, m } = await open();
    expect(m.slice.value).toBeUndefined();
    i.setType('slice');
    await settled();
    expect(m.slice.value).toEqual({ axis: 'x', index: 0, count: 9 });
    const before = steps();
    m.setPosition(4);
    await settled();
    expect(params(ref).type.params.dimension).toEqual({ name: 'x', params: 4 });
    m.setAxis('z');
    await settled();
    expect(params(ref).type.params.dimension).toEqual({ name: 'z', params: 4 });
    expect(m.slice.value).toEqual({ axis: 'z', index: 4, count: 9 });
    expect(steps()).toBe(before + 2);
    // past the grid: its last plane
    m.setPosition(40);
    await settled();
    expect(m.slice.value!.index).toBe(8);
    // frame or plane mode: placed by its form, no Axis and Position
    i.edit('type.params.mode', 'frame');
    await settled();
    expect(m.slice.value).toBeUndefined();
  });
});

describe("a slice's Position dragged", () => {
  it('each move shown at once, the release one step at the last place', async () => {
    const { i, ref, m } = await open();
    i.setType('slice');
    await settled();
    const before = steps();
    const tx = m.positionEdit();
    for (const at of [2, 5, 7]) {
      tx.update(at);
      expect(m.slice.value!.index).toBe(at);
    }
    await tx.commit();
    await settled();
    expect(params(ref).type.params.dimension).toEqual({ name: 'x', params: 7 });
    expect(m.slice.value!.index).toBe(7);
    expect(steps()).toBe(before + 1);
  });
});

describe('the level', () => {
  it('its marker and the other levels quiet; a drag is one step; the field in σ or map units; the color', async () => {
    const { i, ref, m } = await open('isosurface');
    const v = m.info.value!;
    const levels = m.levels.value;
    expect(levels).toHaveLength(2);
    expect(levels[0]).toMatchObject({ id: ref, label: 'Isosurface' });
    expect(levels[0].value).toBeCloseTo(v.stats.mean + 1.5 * v.stats.sigma, 5);
    expect(levels[1].hidden).toBe(true);
    expect(m.levelText.value).toBe('1.5');
    // a drag: one transaction from the first move to the release, one step; each move shown at once
    const before = steps();
    for (const s of [1.6, 1.8, 2]) {
      m.moveLevel(ref, v.stats.mean + s * v.stats.sigma);
      expect(m.level.value).toBeCloseTo(v.stats.mean + s * v.stats.sigma, 2);
    }
    await m.commitLevel();
    await settled();
    expect(steps()).toBe(before + 1);
    expect(params(ref).type.params.isoValue).toEqual({ kind: 'relative', relativeValue: 2 });
    expect(m.levelText.value).toBe('2');
    // typed: in σ; in map units (absolute); text that is no number changes nothing
    expect(m.setLevelText('2.5')).toBe(true);
    await settled();
    expect(params(ref).type.params.isoValue).toEqual({ kind: 'relative', relativeValue: 2.5 });
    m.unit.set('absolute');
    expect(m.otherUnit.value).toBe('2.50 σ');
    expect(m.setLevelText('0.3')).toBe(true);
    await settled();
    expect(params(ref).type.params.isoValue).toEqual({ kind: 'absolute', absoluteValue: 0.3 });
    expect(m.setLevelText('abc')).toBe(false);
    expect(steps()).toBe(before + 3);
    // a typed value reads back as typed, past three digits
    expect(m.setLevelText('0.123456')).toBe(true);
    await settled();
    expect(params(ref).type.params.isoValue).toEqual({ kind: 'absolute', absoluteValue: 0.123456 });
    expect(m.levelText.value).toBe('0.123456');
    m.unit.set('sigma');
    // the tile's color: the picker's pick is its uniform color, one step
    m.setColor(0x00ff00);
    await settled();
    expect(params(ref).colorTheme).toMatchObject({ name: 'uniform', params: { value: 0x00ff00 } });
    expect(m.tile.value).toEqual(['#00ff00']);
  });
});

describe("a direct volume's transfer function", () => {
  // a direct volume draws only with a GPU (none in the quick lane): its node is a stand-in with the engine's own
  // definition (the presets) and the params a direct volume has; what runs is recorded
  it('its points over the map; a curve edited is one step run, its colors the theme’s, its points inline; the presets', async () => {
    const { i } = await open();
    const ran: { id: string; args: any }[] = [];
    const values = new State<Record<string, unknown> | undefined>({
      type: {
        name: 'direct-volume',
        params: {
          controlPoints: [
            [0.2, 0],
            [0.5, 0.05],
            [0.8, 0],
          ],
        },
      },
      colorTheme: {
        name: 'volume-value',
        params: { colorList: { kind: 'interpolate', colors: [0x0000ff, 0xff0000] } },
      },
    });
    const standIn = Object.create(i) as NodeInspector;
    Object.defineProperties(standIn, {
      values: { value: values },
      type: { value: new State('direct-volume') },
      inspection: { value: i.inspection },
    });
    const m = new VolumeReprModel(standIn, rows!, async (id, args) => {
      ran.push({ id, args });
      return { ok: true } as never;
    });
    const v = m.info.value!;
    const span = v.stats.max - v.stats.min;
    expect(m.isCurve.value).toBe(true);
    expect(m.level.value).toBeUndefined();
    const points = m.points.value;
    expect(points.map((p) => Number(((p.x - v.stats.min) / span).toFixed(3)))).toEqual([0.2, 0.5, 0.8]);
    // colored by the theme's list along the map: blue to red
    expect(points[0].color).not.toBe(points[2].color);
    expect(m.presets.length).toBeGreaterThan(1);
    const edited = points.map((p, k) => ({ ...p, alpha: k === 1 ? 0.5 : p.alpha, color: 0x00ff00 }));
    m.changePoints(edited);
    expect(m.points.value[1].alpha).toBe(0.5);
    await m.commitPoints();
    expect(ran).toHaveLength(1);
    const { id, args } = ran[0];
    expect(id).toBe('volume.set-representation');
    expect(args.params.controlPoints).toEqual([
      [0.2, 0],
      [0.5, 0.5],
      [0.8, 0],
    ]);
    expect(args.params.colorTheme).toMatchObject({
      name: 'volume-value',
      params: {
        colorList: {
          kind: 'interpolate',
          colors: [
            [0x00ff00, 0.2],
            [0x00ff00, 0.5],
            [0x00ff00, 0.8],
          ],
        },
        domain: { name: 'custom', params: [v.stats.min, v.stats.max] },
      },
    });
    m.dispose();
  });
});

describe('a level dragged, a curve edited: the node shown again once the run ends', () => {
  it('a drag that changes nothing (back where it was) shows the node’s level, not the dragged one', async () => {
    const { i, ref, m } = await open();
    const now = m.level.value!;
    // a value whose iso value rounds to the node's own: the run changes nothing, so no read follows
    m.moveLevel(ref, now + 1e-9);
    await m.commitLevel();
    await settled();
    expect(m.level.value).toBe(now);
  });

  it('a drag whose transaction ended mid-press (Undo, a refusal) ignores its later frames: no transaction of its own', async () => {
    const { i, ref, m } = await open();
    const { stats } = m.info.value!;
    const begun: Transaction<unknown>[] = [];
    const begin = i.begin.bind(i);
    const spy = vi.spyOn(i, 'begin').mockImplementation((path) => {
      const tx = begin(path);
      begun.push(tx);
      return tx;
    });
    m.moveLevel(ref, stats.mean + 1.7 * stats.sigma);
    await settled();
    // ended under the press (a cancel stands for Undo or a send refused)
    await begun[0].cancel();
    await settled();
    const before = steps();
    for (const s of [1.8, 1.9]) m.moveLevel(ref, stats.mean + s * stats.sigma);
    await m.commitLevel();
    await settled();
    expect(begun).toHaveLength(1);
    expect(steps()).toBe(before);
    expect(params(ref).type.params.isoValue).toEqual({ kind: 'relative', relativeValue: 1.5 });
    // the next press is its own
    m.moveLevel(ref, stats.mean + 2 * stats.sigma);
    await m.commitLevel();
    await settled();
    expect(begun).toHaveLength(2);
    spy.mockRestore();
  });

  it('a drag released where it was last moved says nothing of a no-op at its end', async () => {
    const { i, ref, m } = await open();
    const { stats } = m.info.value!;
    // what the status line is told: each run's message
    const said: string[] = [];
    const heard = plugin.events.command.subscribe((e) => {
      if (e.result.ok && e.result.message) said.push(e.result.message);
    });
    const before = steps();
    for (const s of [1.6, 1.8, 2]) m.moveLevel(ref, stats.mean + s * stats.sigma);
    // the release: the histogram's last run, where it was let go, the same level again
    m.moveLevel(ref, stats.mean + 2 * stats.sigma);
    await m.commitLevel();
    await settled();
    expect(params(ref).type.params.isoValue).toEqual({ kind: 'relative', relativeValue: 2 });
    expect(steps()).toBe(before + 1);
    heard.unsubscribe();
    expect(said.filter((t) => /so already/.test(t))).toEqual([]);
    expect(m.level.value).toBeCloseTo(stats.mean + 2 * stats.sigma, 5);
  });

  it('a curve whose run fails shows the node’s points again, not the edited ones', async () => {
    const { i } = await open();
    const values = new State<Record<string, unknown> | undefined>({
      type: {
        name: 'direct-volume',
        params: {
          controlPoints: [
            [0.2, 0],
            [0.5, 0.05],
            [0.8, 0],
          ],
        },
      },
      colorTheme: { name: 'uniform', params: {} },
    });
    const standIn = Object.create(i) as NodeInspector;
    Object.defineProperties(standIn, {
      values: { value: values },
      type: { value: new State('direct-volume') },
      inspection: { value: i.inspection },
    });
    const m = new VolumeReprModel(standIn, rows!, async () => {
      throw new Error('refused');
    });
    m.changePoints(m.points.value.map((p) => ({ ...p, alpha: 0.9 })));
    // the edited curve shown at once; refused at the release, rolled back with its reason (no step)
    expect(m.points.value.map((p) => p.alpha)).toEqual([0.9, 0.9, 0.9]);
    const failed: string[] = [];
    const sub = plugin.commands.transactions.failures.subscribe((f) => failed.push(f.reason));
    await m.commitPoints();
    sub.unsubscribe();
    expect(failed.some((r) => /refused/.test(r))).toBe(true);
    expect(m.points.value.map((p) => p.alpha)).toEqual([0, 0.05, 0]);
    m.dispose();
  });

  it('a curve dragged: the volume follows once the drag rests, one gesture; a cancel puts the node’s own back', async () => {
    const { i } = await open();
    const controlPoints = [
      [0.2, 0],
      [0.5, 0.05],
      [0.8, 0],
    ];
    const colorTheme = { name: 'uniform', params: {} };
    const values = new State<Record<string, unknown> | undefined>({
      type: { name: 'direct-volume', params: { controlPoints } },
      colorTheme,
    });
    const standIn = Object.create(i) as NodeInspector;
    Object.defineProperties(standIn, {
      values: { value: values },
      type: { value: new State('direct-volume') },
      inspection: { value: i.inspection },
    });
    const ran: { alpha: number; gesture?: string; args: any }[] = [];
    const m = new VolumeReprModel(standIn, rows!, async (_id, args: any, o) => {
      ran.push({ alpha: args.params.controlPoints[1][1], gesture: o?.gesture, args });
      return { ok: true } as never;
    });
    const from = m.points.value;
    const to = (alpha: number) => m.changePoints(from.map((p, k) => (k === 1 ? { ...p, alpha } : p)));
    const rest = async (ms: number) => {
      await vi.advanceTimersByTimeAsync(ms);
    };
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance'] });
    try {
      for (const a of [0.1, 0.2, 0.3]) {
        to(a);
        await rest(50);
      }
      // in motion: shown, not sent
      expect([m.points.value[1].alpha, ran.length]).toEqual([0.3, 0]);
      await rest(400);
      expect(ran.map((r) => r.alpha)).toEqual([0.3]);
      to(0.4);
      // let go: no wait
      await m.commitPoints();
      expect(ran.map((r) => r.alpha)).toEqual([0.3, 0.4]);
      expect(ran[0].gesture).toBeDefined();
      expect(ran[1].gesture).toBe(ran[0].gesture);
      ran.length = 0;
      to(0.6);
      await rest(400);
      to(0.7);
      await m.cancelPoints();
      expect(ran.map((r) => r.alpha)).toEqual([0.6, 0.05]);
      expect(ran[1].args.params).toEqual({ controlPoints, colorTheme });
      // cancelled before anything was sent: nothing is
      ran.length = 0;
      to(0.6);
      await m.cancelPoints();
      expect(ran).toEqual([]);
    } finally {
      vi.useRealTimers();
      m.dispose();
    }
  });
});
