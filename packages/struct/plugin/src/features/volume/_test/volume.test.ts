/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { VolumeInstances } from '@molstar/engine/state/transforms/volume/ops';
import { Grid } from '@molstar/model/model/volume/grid';
import type { CameraState } from '../../camera/index.js';
import type { LoadEvent, LoadResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { Volume } from '../index.js';
import { ccp4Map, MemoryAssets } from './fixtures.js';
import { manualClock } from '../../../engine/ports.js';
import { createStructPlugin } from '../../../plugin.js';
import { MinimalStructPluginSpec } from '../../../spec-minimal.js';

// One plugin for the file, reset by `session.clear` (plugin › Testing); maps of 8³ values made here.
let p: StructPluginInternals;
beforeAll(async () => {
  p = (await testStructPlugin({ features: [Volume] })) as StructPluginInternals;
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await p.commands.run('session.clear', { confirm: true });
  await p.settle();
});

async function value<T>(r: Promise<{ ok: boolean; value?: unknown; message?: string; detail?: unknown }>) {
  const out = await r;
  if (!out.ok) throw Object.assign(new Error(out.message), { detail: out.detail });
  return out.value as T;
}

const steps = () => p.models.history.steps.value.length;
const load = (name = 'blob.ccp4', more: object = {}) =>
  value<LoadResult>(p.api.data.loadVolume({ file: ccp4Map(name), ...more }));

type Repr = {
  type: { name: string; params: { isoValue?: unknown } };
  colorTheme: { name: string; params: { volume?: { ref?: string } } };
};
const params = (ref: string) => p.host.engine.state.data.cells.get(ref)!.transform.params as Repr;
const reprOf = (r: LoadResult) => r.made.find((m) => m.kind === 'volume-representation')!.ref;
const volumeOf = (r: LoadResult) => r.made.find((m) => m.kind === 'volume')!.ref;

describe('data.load-volume', () => {
  it('a map is one step: one volume node, an isosurface at 1.5 σ, its statistics and histogram; `loaded` once', async () => {
    const before = steps();
    const heard: LoadEvent[] = [];
    const off = p.registry.listen('loaded', (e) => heard.push(e as LoadEvent));
    const r = await load();
    off();
    await p.settle();
    expect(r.made.map((m) => m.kind)).toEqual(['volume', 'volume-representation']);
    expect(steps()).toBe(before + 1);
    expect(params(reprOf(r)).type).toMatchObject({
      name: 'isosurface',
      params: { isoValue: { kind: 'relative', relativeValue: 1.5 } },
    });
    // one scene root for the map: its custom properties are plumbing, not a second volume
    expect(p.models.scene.roots.value.map((n) => n.kind)).toEqual(['volume']);
    const [row] = p.models.volumes.value;
    expect(row).toMatchObject({ ref: volumeOf(r), representations: [reprOf(r)] });
    expect(row.stats.max).toBeCloseTo(1, 5);
    expect(row.histogram).toHaveLength(p.config.volume.histogramBins);
    expect(row.histogram.reduce((a, b) => a + b, 0)).toBe(9 ** 3);
    expect(heard).toHaveLength(1);
    expect(heard[0].made.map((m) => m.kind)).toContain('volume');
    expect(await value(p.api.volume.list())).toEqual([{ ref: row.ref, label: row.label }]);
  });

  it('a map alone is framed: `camera.frame` needs anything loaded, not a structure; nothing is refused', async () => {
    const r = await load();
    await p.settle();
    const last = p.behaviors.list().find((b) => b.id === 'camera.behavior.frame-on-load')?.last;
    expect(last).toMatchObject({ command: 'camera.frame', outcome: { ok: true } });
    // the pending camera looks at the map's middle, from outside it
    const sphere = Grid.getBoundingSphere(p.host.engine.state.data.cells.get(volumeOf(r))!.obj!.data.grid);
    const camera = await value<CameraState>(p.commands.run('camera.snapshot'));
    expect(Vec3.distance(Vec3.create(...camera.target), sphere.center)).toBeLessThan(1e-3);
    expect(Vec3.distance(Vec3.create(...camera.position), sphere.center)).toBeGreaterThan(sphere.radius);
    // orienting is by a structure's axes
    expect(p.commands.describe('camera.orient')).toMatchObject({ available: false });
  });

  it('a map moved, or drawn at several places, is framed where it is drawn', async () => {
    const r = await load();
    await p.settle();
    const { engine } = p.host;
    const own = Grid.getBoundingSphere(engine.state.data.cells.get(volumeOf(r))!.obj!.data.grid);
    const at = (x: number) => Vec3.add(Vec3(), own.center, Vec3.create(x, 0, 0));
    const framed = async () => {
      await value(p.commands.run('camera.frame', {}));
      return Vec3.create(...(await value<CameraState>(p.commands.run('camera.snapshot'))).target);
    };
    const shift = (x: number) => Mat4.fromTranslation(Mat4(), Vec3.create(x, 0, 0));
    await value(p.commands.run('volume.transform', { ref: volumeOf(r), matrix: shift(100) }));
    expect(Vec3.distance(await framed(), at(100))).toBeLessThan(1e-3);
    // and the moved one at two places: the middle of both
    const moved = [...engine.state.data.cells.values()].find((c) =>
      /volume-transform$/.test(c.transform.transformer.id),
    )!;
    const data = (x: number) => ({
      transform: { name: 'matrix' as const, params: { data: shift(x), transpose: false } },
    });
    await engine
      .build()
      .to(moved.transform.ref)
      .apply(VolumeInstances, {
        mode: 'transforms',
        transforms: [{ transform: data(0).transform }, { transform: data(60).transform }],
      })
      .commit();
    await p.settle();
    // (30 from either; the one sphere around several is the engine's approximation)
    expect(Vec3.distance(await framed(), at(130))).toBeLessThan(6);
  });

  it('a map opened by any load goes through it: its level, absolute when asked', async () => {
    const before = steps();
    const r = await value<LoadResult>(p.api.data.loadFiles({ files: [ccp4Map('dropped.ccp4')] }));
    expect(params(reprOf(r)).type.params.isoValue).toEqual({ kind: 'relative', relativeValue: 1.5 });
    const abs = await load('abs.ccp4', { isoLevel: { value: 0.5, unit: 'absolute' } });
    expect(params(reprOf(abs)).type.params.isoValue).toEqual({ kind: 'absolute', absoluteValue: 0.5 });
    // one undo step each
    expect(steps()).toBe(before + 2);
  });

  it('a map past the bound is refused before it is read (EC-352); `whole` reads it; one source only (EC-244)', async () => {
    const small = (await testStructPlugin({
      features: [Volume],
      config: { data: { volume: { maxBytes: 1_000 } } },
    })) as StructPluginInternals;
    try {
      const refused = await small.api.data.loadVolume({ file: ccp4Map('big.ccp4') });
      expect(refused).toMatchObject({ ok: false, detail: { code: 'struct.volume.too-large' } });
      expect(small.models.history.steps.value).toHaveLength(0);
      const whole = await small.api.data.loadVolume({ file: ccp4Map('big.ccp4'), mode: 'whole' });
      expect(whole.ok).toBe(true);
    } finally {
      await small.dispose();
    }
    const two = await p.api.data.loadVolume({ file: ccp4Map('a.ccp4'), url: 'fixture:a.ccp4' });
    expect(two).toMatchObject({ ok: false, code: 'invalid' });
    const unknown = await p.api.data.loadVolume({ source: 'nowhere', id: '1cbs' });
    expect(unknown).toMatchObject({ ok: false, code: 'invalid', detail: { code: 'struct.data.unknown-source' } });
  });

  it('what is not a map fails, nothing made; an entry past the file fails', async () => {
    const before = steps();
    const pdb = await p.api.data.loadVolume({
      data: 'ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n',
      format: 'pdb',
    });
    expect(pdb).toMatchObject({ ok: false, detail: { code: 'struct.volume.not-a-volume' } });
    const entry = await p.api.data.loadVolume({ file: ccp4Map('one.ccp4'), entry: 3 });
    expect(entry).toMatchObject({ ok: false, detail: { code: 'struct.volume.no-entry' } });
    expect(p.host.engine.state.data.cells.size).toBe(1);
    expect(steps()).toBe(before);
  });
});

describe('the volume commands', () => {
  it('set-isovalue on a map sets each level; on one representation that one; the same twice changes nothing', async () => {
    const r = await load();
    const repr = reprOf(r);
    const slice = await value<{ ref: string }>(p.api.volume.addRepresentation({ volume: volumeOf(r), type: 'slice' }));
    expect(params(slice.ref).type.name).toBe('slice');
    const set = await p.api.volume.setIsovalue({ ref: volumeOf(r), value: 2, unit: 'sigma' });
    expect(set).toMatchObject({ ok: true, result: { changed: true } });
    expect(params(repr).type.params.isoValue).toEqual({ kind: 'relative', relativeValue: 2 });
    const again = await p.api.volume.setIsovalue({ ref: volumeOf(r), value: 2, unit: 'sigma' });
    expect(again).toMatchObject({ ok: true, result: { changed: false } });
    await p.api.volume.setIsovalue({ ref: repr, value: 0.25, unit: 'absolute' });
    expect(params(repr).type.params.isoValue).toEqual({ kind: 'absolute', absoluteValue: 0.25 });
    await p.commands.run('history.undo');
    expect(params(repr).type.params.isoValue).toEqual({ kind: 'relative', relativeValue: 2 });
  });

  it('set-representation keeps what carries over across a type change; a theme by name', async () => {
    const r = await load();
    const repr = reprOf(r);
    await value(p.api.volume.setRepresentation({ ref: repr, params: { alpha: 0.5 } }));
    expect((params(repr).type.params as { alpha?: number }).alpha).toBe(0.5);
    // (the direct volume and its transfer function draw on a GPU only: the native GL lane's)
    await value(p.api.volume.setRepresentation({ ref: repr, type: 'dots' }));
    expect(params(repr).type.name).toBe('dot');
    expect((params(repr).type.params as { alpha?: number }).alpha).toBe(0.5);
    const theme = { colorTheme: { name: 'volume-value' } };
    await value(p.api.volume.setRepresentation({ ref: repr, params: theme }));
    expect(params(repr).colorTheme.name).toBe('volume-value');
    const same = await p.api.volume.setRepresentation({ ref: repr, params: { alpha: 0.5 } });
    expect(same).toMatchObject({ ok: true, result: { changed: false } });
  });

  it('color-from colors by another volume (`external-volume`, by ref); never itself; `null` back to uniform', async () => {
    const a = await load('a.ccp4');
    const b = await load('b.ccp4');
    await value(p.api.volume.colorFrom({ ref: volumeOf(a), source: volumeOf(b) }));
    const theme = params(reprOf(a)).colorTheme;
    expect(theme.name).toBe('external-volume');
    expect(theme.params.volume?.ref).toBe(volumeOf(b));
    const self = await p.api.volume.colorFrom({ ref: volumeOf(a), source: volumeOf(a) });
    expect(self).toMatchObject({ ok: false, detail: { code: 'struct.volume.color-self' } });
    await value(p.api.volume.colorFrom({ ref: volumeOf(a), source: null }));
    expect(params(reprOf(a)).colorTheme.name).toBe('uniform');
  });

  it('transform places the map by a decorator (no second node); a matrix of 15 numbers fails', async () => {
    const r = await load();
    const m = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 5, 0, 0, 1];
    await value(p.api.volume.transform({ ref: volumeOf(r), matrix: m }));
    await p.settle();
    expect(p.models.scene.roots.value.map((n) => n.kind)).toEqual(['volume']);
    expect(p.models.volumes.value[0].representations).toEqual([reprOf(r)]);
    const same = await p.api.volume.transform({ ref: volumeOf(r), matrix: m });
    expect(same).toMatchObject({ ok: true, result: { changed: false } });
    const bad = await p.api.volume.transform({ ref: volumeOf(r), matrix: m.slice(1) });
    expect(bad).toMatchObject({ ok: false, detail: { code: 'struct.volume.bad-matrix' } });
  });

  it('the eye and remove: removing a map leaves none of its cells; not a volume is not found', async () => {
    const r = await load();
    await value(p.api.volume.setVisibility({ ref: volumeOf(r), visible: false }));
    expect(p.host.engine.state.data.cells.get(volumeOf(r))!.state.isHidden).toBe(true);
    await value(p.api.volume.remove({ ref: volumeOf(r) }));
    await p.settle();
    expect(p.host.engine.state.data.cells.size).toBe(1);
    expect(p.models.volumes.value).toEqual([]);
    const missing = await p.api.volume.remove({ ref: 'nothing' });
    expect(missing).toMatchObject({ ok: false, detail: { code: 'struct.scene.not-found' } });
  });
});

describe('a pasted map', () => {
  it('base64 with `binary` loads; text without it for a binary format is refused in words, nothing left', async () => {
    const map = ccp4Map('pasted').bytes as Uint8Array;
    const b64 = Buffer.from(map).toString('base64');
    expect(await p.api.data.loadData({ data: b64, format: 'ccp4', binary: true })).toMatchObject({ ok: true });
    await p.commands.run('session.clear', { confirm: true });
    const before = p.host.engine.state.data.cells.size;
    for (const data of [b64, Buffer.from(map).toString('latin1')]) {
      const r = await p.api.data.loadData({ data, format: 'ccp4' });
      expect(r).toMatchObject({ ok: false, detail: { code: 'struct.data.text-for-binary', data: { format: 'ccp4' } } });
      if (!r.ok) expect(r.message).toBe('CCP4/MRC/MAP is binary: give its bytes, or its base64 text with Base64 on');
    }
    expect(p.host.engine.state.data.cells.size).toBe(before);
  });

  it("bytes that are not a map are `struct.data.unreadable`, with the reader's reason (its reader reverts)", async () => {
    const before = p.host.engine.state.data.cells.size;
    const r = await p.api.data.loadData({ data: new Uint8Array(300), format: 'ccp4' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.data.unreadable', data: { format: 'ccp4' } } });
    // the reader's reason; nothing of a binary file
    expect((r as { message: string }).message).toBe(
      'The data could not be read as CCP4/MRC/MAP: ccp4 format error, missing "MAP " string.',
    );
    expect(p.host.engine.state.data.cells.size).toBe(before);
  });
});

describe('EC-352: a map past `config.data.volume.maxBytes` is never loaded whole silently', () => {
  it('refused however it arrives: an extensionless URL, data, a bounded read of its own URL', async () => {
    const map = ccp4Map('big').bytes;
    const q = (await createStructPlugin(
      {
        features: [...MinimalStructPluginSpec().features, Volume],
        config: { security: { host: 'test' }, data: { volume: { maxBytes: 1_000 } } },
      },
      { assets: () => ({ manager: new MemoryAssets({ 'fixture:map': map }) }), clock: manualClock() },
    )) as StructPluginInternals;
    try {
      // told by its first bytes, routed to the map load, refused there
      const url = await q.api.data.loadUrl({ url: 'fixture:map' });
      expect(url).toMatchObject({ ok: false, detail: { code: 'struct.volume.too-large' } });
      const data = await q.api.data.loadData({ data: map, format: 'ccp4' });
      expect(data).toMatchObject({ ok: false, detail: { code: 'struct.volume.too-large' } });
      // its own URL read with the bound: the read stops there
      const own = await q.api.data.loadVolume({ url: 'fixture:map' });
      expect(own).toMatchObject({ ok: false, detail: { code: 'struct.volume.too-large' } });
      expect(q.host.engine.state.data.cells.size).toBe(1);
      expect(q.models.history.steps.value).toHaveLength(0);
      // `whole` reads it
      expect(await q.api.data.loadVolume({ url: 'fixture:map', mode: 'whole' })).toMatchObject({ ok: true });
    } finally {
      await q.dispose();
    }
  });
});

describe('a session with a volume', () => {
  it('opens again: its format’s cells are in the language, its map read from the archive', async () => {
    // the session's language lists Volume's format transformers (`parse-ccp4` was "not in this composition"), and the
    // map, held in the archive, is a view inside the unzipped bytes: the reader keeps to the view (`SimpleBuffer`)
    const r = await p.api.data.loadVolume({ file: ccp4Map('blob.ccp4') });
    expect(r.ok).toBe(true);
    const levels = p.models.volumes.value[0].levels.length;
    const saved = (await p.commands.run('session.save', {})) as {
      ok: boolean;
      value?: { name: string; bytes: Uint8Array };
    };
    expect(saved.ok).toBe(true);
    await p.commands.run('session.clear', { confirm: true });
    expect(p.models.volumes.value).toEqual([]);
    const opened = await p.commands.run('session.open', { file: saved.value! });
    expect(opened).toMatchObject({ ok: true });
    expect((opened as { value?: { placeholders: number } }).value?.placeholders).toBe(0);
    await p.settle();
    expect(p.models.volumes.value).toHaveLength(1);
    expect(p.models.volumes.value[0].levels).toHaveLength(levels);
    await p.commands.run('session.clear', { confirm: true });
  });
});
