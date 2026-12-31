/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readdirSync, readFileSync } from 'node:fs';
import { join, relative } from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import type { StructPluginInternals } from '../../../plugin.js';
import { FullStructPluginSpec } from '../../../spec-full.js';
import { ScenePluginSpec } from '../../../mvs.js';
import { MinimalStructPluginSpec } from '../../../spec-minimal.js';
import { testStructPlugin } from '../../../testing.js';
import { fakeImagePass, withImagePass } from '../../../testing-canvas.js';
import { Canvas } from '../index.js';
import { AllCanvasParts } from '../parts/all.js';
import { OcclusionPart } from '../parts/occlusion.js';
import { AllLazyCanvasParts, LazyIllumination, LazyMultiSample, LazyOcclusion, LazyShadow } from '../parts/lazy.js';
import type { AnyCanvasPart, LazyCanvasPart } from '../part.js';
import { standInCanvasHost } from './stand-in.js';

// The canvas's parts (plugin › Canvas › Parts): the part, its lazy loader, or neither.

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

async function composed(parts: readonly AnyCanvasPart[]) {
  q = (await testStructPlugin({
    features: FullStructPluginSpec(Canvas.with({ parts })).features,
    replace: true,
  })) as StructPluginInternals;
  return q;
}

/** A view drawing from the engine's lists, as the page's and the headless hosts are given them. */
async function attach(p: StructPluginInternals) {
  const { canvas3dEffects: effects, canvas3dPasses: passes } = p.host.engine;
  const standIn = standInCanvasHost(undefined, { effects, passes });
  await p.attachCanvas(standIn.host);
  return standIn;
}

/** `part`'s loader with its fetch in the test's hands. */
function held(part: LazyCanvasPart) {
  const fetches: { resolve(): void; fail(message: string): void }[] = [];
  const load = () =>
    new Promise<Awaited<ReturnType<LazyCanvasPart['load']>>>((resolve, reject) =>
      fetches.push({
        resolve: () => void part.load().then(resolve, reject),
        fail: (message) => reject(new Error(message)),
      }),
    );
  return { part: { ...part, load }, fetches };
}

const drawn = () => q!.models.canvas.drawn.value!;
const shadow = (on: boolean) => q!.commands.run('canvas.set', { look: { shadow: { on } } });
const codes = () => q!.log.entries.value.map((e) => e.code);

describe('the two forms', () => {
  it('each part has a loader of its id that brings the same part', async () => {
    expect(AllLazyCanvasParts.map((p) => [p.kind, p.id])).toEqual(AllCanvasParts.map((p) => [p.kind, p.id]));
    for (const [i, lazy] of AllLazyCanvasParts.entries()) {
      const { entry } = await lazy.load();
      const mine = AllCanvasParts[i].entry;
      expect(entry.canvas3d?.effects?.[0]).toBe(mine.canvas3d?.effects?.[0]);
      expect(entry.canvas3d?.passes).toEqual(mine.canvas3d?.passes);
    }
  });

  it('they are all the engine has', () => {
    const effects = AllCanvasParts.flatMap((p) => p.entry.canvas3d?.effects ?? []);
    expect(new Set(effects)).toEqual(new Set(DefaultCanvasEffects));
    expect(Object.assign({}, ...AllCanvasParts.map((p) => p.entry.canvas3d?.passes))).toEqual(DefaultPasses);
  });

  it("a loader's place in the effects' order is its effect's", () => {
    for (const e of DefaultCanvasEffects) {
      const { chain } = AllLazyCanvasParts.find((p) => p.id === e.id)!;
      if (!('stage' in e)) expect(chain).toBeUndefined();
      else {
        const { param, stage, order, classes, after, before } = e as ScreenEffect;
        expect({ after: undefined, before: undefined, classes: undefined, ...chain }).toEqual({
          param,
          stage,
          order,
          classes,
          after,
          before,
        });
      }
    }
  });

  it('settings show the same whether the parts are here or lazy', async () => {
    await attach(await composed(AllCanvasParts));
    await q!.settle();
    const here = drawn();
    await q!.dispose();
    await attach(await composed(AllLazyCanvasParts));
    await q!.settle();
    expect(q!.host.engine.canvas3dEffects.has('shadow')).toBe(false);
    expect([...drawn().effects].sort()).toEqual([...here.effects].sort());
    expect(drawn().passes).toEqual(here.passes);
    expect(JSON.stringify(drawn().order)).toBe(JSON.stringify(here.order));
  });

  it('neither: the canvas draws with none and shows none', async () => {
    await attach(await composed([]));
    await q!.settle();
    expect(drawn()).toMatchObject({ effects: [], passes: [] });
  });

  it('a scene in a page has every part, its code in the start for smooth edges alone', async () => {
    q = (await testStructPlugin({ ...ScenePluginSpec(), replace: true })) as StructPluginInternals;
    const { canvas3dEffects } = q.host.engine;
    expect([canvas3dEffects.has('antialiasing'), canvas3dEffects.has('outline')]).toEqual([true, false]);
    await attach(q);
    await q.settle();
    expect([...drawn().effects, ...drawn().passes].sort()).toEqual(AllCanvasParts.map((p) => p.id).sort());
    await q.commands.run('canvas.set', { look: { outline: { on: true } } });
    await q.settle();
    expect(canvas3dEffects.has('outline')).toBe(true);
  });

  it('the minimal composition smooths the edges, its code in the start, and has no other', async () => {
    q = (await testStructPlugin({
      features: MinimalStructPluginSpec().features,
      replace: true,
    })) as StructPluginInternals;
    // here before any view asks for it
    expect(q.host.engine.canvas3dEffects.has('antialiasing')).toBe(true);
    const { props } = await attach(q);
    await q.settle();
    expect(drawn()).toMatchObject({ effects: ['antialiasing'], passes: ['multiSample'] });
    expect(props.postprocessing.antialiasing.name).not.toBe('off');
    expect(props.multiSample.mode).not.toBe('off');
  });
});

describe('a lazy part', () => {
  it('loads when first needed, never without a view, and draws the value set meanwhile', async () => {
    const h = held(LazyShadow);
    await composed([OcclusionPart, h.part]);
    await shadow(true);
    expect(h.fetches).toHaveLength(0);
    await shadow(false);
    const view = await attach(q!);
    await q!.settle();
    expect(h.fetches).toHaveLength(0);
    expect(drawn().effects).toEqual(['occlusion', 'shadow']);

    await q!.commands.run('canvas.set', { look: { shadow: { on: true, params: { steps: 3 } } } });
    await vi.waitFor(() => expect(h.fetches).toHaveLength(1));
    await vi.waitFor(() => expect(drawn().loading).toEqual(['shadow']));
    // the look is what was asked for all along
    expect(q!.models.canvas.look().value.shadow.on).toBe(true);
    let settled = false;
    const settle = q!.settle().then(() => (settled = true));
    await new Promise((r) => setTimeout(r, 10));
    expect(settled).toBe(false);
    h.fetches[0].resolve();
    await settle;
    expect(drawn().loading).toBeUndefined();
    expect(q!.host.engine.canvas3dEffects.has('shadow')).toBe(true);
    expect(view.props.postprocessing.shadow).toMatchObject({ name: 'on', params: { steps: 3 } });
    expect(q!.models.canvas.look().value.shadow.on).toBe(true);

    await shadow(false);
    await shadow(true);
    expect(h.fetches).toHaveLength(1);
  });

  it('that fails says so, keeps what was asked for, and loads again once turned off and on', async () => {
    const h = held(LazyShadow);
    await attach(await composed([h.part]));
    await shadow(true);
    await vi.waitFor(() => expect(h.fetches).toHaveLength(1));
    h.fetches[0].fail('offline');
    await q!.settle();
    expect(drawn().failed).toEqual({ shadow: 'offline' });
    expect(codes()).toContain('struct.canvas.part-failed');
    expect(q!.models.canvas.look().value.shadow.on).toBe(true);
    // another edit is no new try
    await q!.commands.run('canvas.set', { look: { outline: { on: true } } });
    expect(h.fetches).toHaveLength(1);

    await shadow(false);
    await q!.settle();
    expect(drawn().failed).toBeUndefined();
    await shadow(true);
    await vi.waitFor(() => expect(h.fetches).toHaveLength(2));
    h.fetches[1].resolve();
    await q!.settle();
    expect(drawn().failed).toBeUndefined();
    expect(q!.host.engine.canvas3dEffects.has('shadow')).toBe(true);
  });

  it('is loaded before a session that uses it shows', async () => {
    await composed([LazyShadow]);
    await attach(q!);
    await shadow(true);
    const saved = await q!.commands.run('session.save', {});
    const { bytes, name } = (saved as { value: { bytes: Uint8Array; name: string } }).value;
    await q!.dispose();
    const h = held(LazyShadow);
    await attach(await composed([h.part]));
    const opening = q!.commands.run('session.open', { file: { name, bytes } } as never);
    await vi.waitFor(() => expect(h.fetches).toHaveLength(1));
    expect(q!.models.canvas.committedLook().value.shadow.on).toBe(false);
    h.fetches[0].resolve();
    expect((await opening).ok).toBe(true);
    expect(q!.models.canvas.committedLook().value.shadow.on).toBe(true);
  });

  it('gone with the plugin: one that arrives after its disposal joins nothing', async () => {
    const h = held(LazyShadow);
    const p = await composed([h.part]);
    await attach(p);
    await shadow(true);
    await vi.waitFor(() => expect(h.fetches).toHaveLength(1));
    const { canvas3dEffects } = p.host.engine;
    await p.dispose();
    q = undefined;
    h.fetches[0].resolve();
    await new Promise((r) => setTimeout(r, 10));
    expect(canvas3dEffects.has('shadow')).toBe(false);
  });
});

describe('a part that joins', () => {
  const look = () => q!.models.canvas.committedLook('main').value;

  it('leaves the look as it is: what an effect that is off keeps, the clipping, everything else', async () => {
    const h = held(LazyShadow);
    const standIn = await attach(await composed([OcclusionPart, h.part]));
    await q!.commands.run('canvas.set', { look: { occlusion: { on: true, params: { radius: 7 } } } } as never);
    await q!.commands.run('canvas.set', { look: { occlusion: { on: false } } });
    await shadow(true);
    // the engine reads the clipping radius off the camera: what it says is no one's setting
    standIn.canvas3d.setProps({ cameraClipping: { ...standIn.canvas3d.props.cameraClipping, radius: 42 } });
    const before = look();
    expect(before.occlusion.params).toMatchObject({ radius: 7 });
    h.fetches[0].resolve();
    await q!.settle();
    expect(q!.host.engine.canvas3dEffects.has('shadow')).toBe(true);
    expect(look()).toEqual(before);
  });

  it('is no engine write, before the look is first drawn either', async () => {
    const h = held(LazyShadow);
    await composed([OcclusionPart, h.part]);
    await shadow(true);
    await q!.commands.run('canvas.set', { look: { fog: { on: true, intensity: 33 } } });
    const before = look();
    // loaded in the step the view attaches: the canvas still has its own defaults
    const attached = attach(q!);
    await vi.waitFor(() => expect(h.fetches).toHaveLength(1), { interval: 0 });
    h.fetches[0].resolve();
    const standIn = await attached;
    await q!.settle();
    expect(look()).toEqual(before);
    expect(standIn.canvas3d.props.cameraFog).toMatchObject({ name: 'on', params: { intensity: 33 } });
  });

  it('is waited for by a snapshot step; a step shown meanwhile wins', async () => {
    const h = held(LazyShadow);
    await attach(await composed([OcclusionPart, h.part]));
    const engine = q!.host.engine;
    const step = (on: boolean) => ({
      ...engine.state.getSnapshot({ canvas3d: false }),
      custom: { 'struct:canvas-look': { main: { shadow: { on } } } },
    });
    const first = engine.state.setSnapshot(step(true) as never);
    await vi.waitFor(() => expect(h.fetches).toHaveLength(1));
    expect(look().shadow.on).toBe(false);
    const second = engine.state.setSnapshot(step(false) as never);
    await second;
    h.fetches[0].resolve();
    await first;
    await q!.settle();
    expect(look().shadow.on).toBe(false);
    await engine.state.setSnapshot(step(true) as never);
    expect(look().shadow.on).toBe(true);
  });

  it('is not fetched for a canvas that draws with lists of its own, nor for one that is not there', async () => {
    const h = held(LazyShadow);
    await composed([OcclusionPart, h.part]);
    await shadow(true);
    await q!.models.canvas.ready({ image: true });
    await q!.attachCanvas(standInCanvasHost(undefined, { effects: DefaultCanvasEffects, passes: DefaultPasses }).host);
    await q!.models.canvas.ready({ image: true });
    await q!.settle();
    expect(h.fetches).toHaveLength(0);
  });

  it('whose loader throws at once is tried again too', async () => {
    let calls = 0;
    const load = () => {
      if (calls++ === 0) throw new Error('at once');
      return LazyShadow.load();
    };
    await attach(await composed([OcclusionPart, { ...LazyShadow, load }]));
    await shadow(true);
    await q!.settle();
    await shadow(false);
    await shadow(true);
    await q!.settle();
    expect(q!.host.engine.canvas3dEffects.has('shadow')).toBe(true);
  });
});

describe('an image', () => {
  async function imaging(parts: readonly AnyCanvasPart[]) {
    const p = await composed(parts);
    const { canvas3dEffects: effects, canvas3dPasses: passes } = p.host.engine;
    const fake = fakeImagePass();
    await p.attachCanvas(withImagePass(standInCanvasHost(undefined, { effects, passes }), fake).host);
    return p;
  }
  const image = () => q!.commands.run('export.image', { size: { width: 64, height: 48 }, format: 'rgba' } as never);

  it('waits for what its settings name, multi-sampling with it', async () => {
    const shade = held(LazyShadow);
    const sampling = held(LazyMultiSample);
    await imaging([shade.part, sampling.part, LazyIllumination, LazyOcclusion]);
    await q!.commands.run('settings.set', { area: 'device', values: { multiSample: { mode: 'off' } } } as never);
    await shadow(true);
    const done = vi.fn();
    const run = image().then((r) => (done(), r));
    await vi.waitFor(() => expect(sampling.fetches.length).toBeGreaterThan(0));
    shade.fetches[0].resolve();
    await new Promise((r) => setTimeout(r, 10));
    expect(done).not.toHaveBeenCalled();
    sampling.fetches[0].resolve();
    expect((await run).ok).toBe(true);
    expect(q!.host.engine.canvas3dPasses.has('illumination')).toBe(false);
  });

  it('is refused where a part cannot be had, and the next one tries again', async () => {
    const h = held(LazyShadow);
    await imaging([h.part]);
    await shadow(true);
    await vi.waitFor(() => expect(h.fetches).toHaveLength(1));
    h.fetches[0].fail('offline');
    await q!.settle();
    const refused = image();
    await vi.waitFor(() => expect(h.fetches).toHaveLength(2));
    h.fetches[1].fail('offline');
    expect(await refused).toMatchObject({ ok: false, detail: { code: 'struct.canvas.part-failed' } });
    const second = image();
    await vi.waitFor(() => expect(h.fetches).toHaveLength(3));
    h.fetches[2].resolve();
    expect((await second).ok).toBe(true);
  });
});

describe('a part’s code', () => {
  it('no module is imported for its effect alone: the package says it has none (`sideEffects`)', () => {
    const src = join(import.meta.dirname, '../../..');
    const { sideEffects } = JSON.parse(readFileSync(join(src, '../package.json'), 'utf8'));
    expect(sideEffects).toBe(false);
    const found = readdirSync(src, { recursive: true, encoding: 'utf8' })
      .filter((f) => /\.tsx?$/.test(f) && !f.includes('_test'))
      .filter((f) => /^import '/m.test(readFileSync(join(src, f), 'utf8')));
    expect(found).toEqual([]);
  });

  it('is named by its own module alone: any other import of it would put it in every start', () => {
    const src = join(import.meta.dirname, '../../..');
    const own = join(src, 'features/canvas/parts');
    const files = (dir: string): string[] =>
      readdirSync(dir, { withFileTypes: true }).flatMap((e) => {
        const p = join(dir, e.name);
        if (e.isDirectory()) return e.name === '_test' || p === own ? [] : files(p);
        return p.endsWith('.ts') ? [p] : [];
      });
    const coded = new Set(
      readdirSync(own)
        .flatMap((n) => [
          ...readFileSync(join(own, n), 'utf8').matchAll(
            /^import (?!type )[^;]*? from '(@molstar\/graphics\/[^']+)'/gm,
          ),
        ])
        .map((m) => m[1])
        .filter((m) => !m.endsWith('/params')),
    );
    expect(coded.size).toBeGreaterThan(10);
    const found = files(src).flatMap((f) =>
      [...readFileSync(f, 'utf8').matchAll(/^import (?!type )[^;]*? from '(@molstar\/graphics\/[^']+)'/gm)]
        .filter((m) => coded.has(m[1]))
        .map((m) => `${relative(src, f)}: ${m[1]}`),
    );
    expect(found).toEqual([]);
  });
});
