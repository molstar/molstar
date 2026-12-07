/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { OcclusionProducer } from '@molstar/graphics/canvas3d/effects/occlusion';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { testStructPlugin } from '../../../testing.js';
import { engineLook, patchLook } from '../look.js';
import { propsOfLook } from '../view-props.js';
import { type StandInComposition, standInCanvasHost } from './stand-in.js';

// What the attached canvas draws (plugin › Canvas › Look and device): the canvas's own effects and its context's
// passes, what the device cannot draw, the display range in effect; the look kept through an engine-side write of a
// canvas that lists none or cannot draw one; the effects' order carried in the look.

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

async function attached(composition: StandInComposition = {}) {
  q = (await testStructPlugin({
    features: DefaultStructPluginSpec().features,
    replace: true,
  })) as StructPluginInternals;
  const standIn = standInCanvasHost(undefined, composition);
  await q.attachCanvas(standIn.host);
  await q.settle();
  return standIn;
}

/** A device whose graphics context cannot run occlusion's programs (WebGL1 without its extensions, say). */
const NoOcclusion = {
  backend: 'webgl',
  unsupported: (code: unknown) => OcclusionProducer.programs.includes(code as never),
  illumination: 'no compute shaders',
};

describe('what the canvas draws (`models.canvas.drawn`)', () => {
  it("none without a view; the canvas's own effects and passes once attached, gone with it", async () => {
    q = (await testStructPlugin()) as StructPluginInternals;
    expect(q.models.canvas.drawn.value).toBeUndefined();
    await q.attachCanvas(standInCanvasHost(undefined, { effects: DefaultCanvasEffects, passes: DefaultPasses }).host);
    await q.settle();
    const drawn = q.models.canvas.drawn.value!;
    expect(drawn.effects).toEqual(DefaultCanvasEffects.map((e) => e.id));
    expect(drawn.passes).toEqual(['wboit', 'dpoit', 'volume', 'clipGhost', 'illumination', 'multiSample']);
    expect(drawn.unsupported).toEqual({});
    // the output chain's order: a field per effect it lists, its own order by default
    expect(Object.keys((drawn.order as { params: object }).params)).toEqual(
      expect.arrayContaining(['dof', 'toneMapping', 'antialiasing', 'sharpening']),
    );
    expect(drawn.displayRange).toBe('HDR: off');
    q.detachCanvas();
    await q.settle();
    expect(q.models.canvas.drawn.value).toBeUndefined();
  });

  it('a canvas composing nothing draws nothing optional: no effect, no pass, no order', async () => {
    await attached({ effects: [] });
    expect(q!.models.canvas.drawn.value).toMatchObject({ effects: [], passes: [], unsupported: {} });
    expect(q!.models.canvas.drawn.value!.order).toBeUndefined();
  });

  it("what the device cannot draw, with why (the canvas's effects and passes, never the engine's lists)", async () => {
    await attached({ effects: DefaultCanvasEffects, passes: DefaultPasses, graphics: NoOcclusion });
    expect(q!.models.canvas.drawn.value!.unsupported).toEqual({
      occlusion: 'not supported by the graphics backend (webgl)',
      illumination: 'not supported by this device (no compute shaders)',
    });
    // the engine's own lists stay empty for a canvas attached to it
    expect(q!.host.engine.canvas3dEffects.ids).toEqual([]);
  });

  it('the display range in effect, said again as the device asks another', async () => {
    await attached({ effects: [] });
    await q!.commands.run('settings.set', { area: 'device', values: { displayRange: 'auto' } });
    await q!.settle();
    expect(q!.models.canvas.drawn.value!.displayRange).toBe('HDR: not available (this screen is not HDR)');
  });
});

describe("an engine-side write keeps the look's effects", () => {
  it('a canvas listing none keeps a value aside and reads it back: a snapshot step keeps the look on', async () => {
    const standIn = await attached({ effects: [] });
    await q!.commands.run('canvas.set', { look: { occlusion: { on: true }, outline: { on: true } } });
    await q!.settle();
    const key = (await q!.commands.run('snapshot.add', { title: 'on' })).value as { key: string };
    await q!.commands.run('snapshot.apply', { key: key.key });
    // the step's canvas written by the engine itself, its values as given
    q!.host.engine.setCanvas3DProps({ postprocessing: { ...standIn.props.postprocessing } });
    await q!.settle();
    const look = q!.models.canvas.look().value;
    expect(look.occlusion.on).toBe(true);
    expect(look.outline.on).toBe(true);
    expect(standIn.props.postprocessing.occlusion.name).toBe('on');
  });

  it('an effect this device cannot draw reads off whatever was asked: the look keeps its own', async () => {
    const standIn = await attached({ effects: DefaultCanvasEffects, passes: DefaultPasses, graphics: NoOcclusion });
    await q!.commands.run('canvas.set', { look: { occlusion: { on: true }, outline: { on: true } } });
    await q!.settle();
    // the engine turned occlusion off on this device; the outline it draws
    expect(standIn.props.postprocessing.occlusion.name).toBe('off');
    expect(standIn.props.postprocessing.outline.name).toBe('on');
    q!.host.engine.setCanvas3DProps({ postprocessing: { ...standIn.props.postprocessing } });
    await q!.settle();
    expect(q!.models.canvas.look().value.occlusion.on).toBe(true);
    // a write of what it draws is still the look's (the outline off)
    q!.host.engine.setCanvas3DProps({
      postprocessing: { ...standIn.props.postprocessing, outline: { name: 'off', params: {} } },
    });
    await q!.settle();
    expect(q!.models.canvas.look().value.outline.on).toBe(false);
    expect(q!.models.canvas.look().value.occlusion.on).toBe(true);
  });
});

describe("the effects' order in the look (`effectOrder`, the canvas's `postprocessing.priority`)", () => {
  it('`canvas.set` takes it by effect id and the canvas draws it; a non-number is refused', async () => {
    const standIn = await attached({ effects: DefaultCanvasEffects });
    const r = await q!.commands.run('canvas.set', { look: { effectOrder: { sharpening: -30 } } });
    expect(r.ok).toBe(true);
    await q!.settle();
    expect(q!.models.canvas.look().value.effectOrder).toEqual({ sharpening: -30 });
    expect(standIn.props.postprocessing.priority).toEqual({ sharpening: -30 });
    const bad = await q!.commands.run('canvas.set', { look: { effectOrder: { sharpening: 'first' as never } } });
    expect(bad).toMatchObject({ ok: false, code: 'invalid', message: 'The order of "sharpening" is not a number' });
  });

  it("an older look (none) is read with today's order; an engine write to the defaults fills the listed effects' own", async () => {
    const standIn = await attached({ effects: DefaultCanvasEffects });
    // a look saved before the order, read over the defaults (a session, a step: `patchLook(lookDefaults, saved)`)
    const { effectOrder: _, ...older } = engineLook();
    const read = patchLook(engineLook(), older as never);
    expect(read.effectOrder).toEqual({});
    // drawn with an empty order (the effects' own) over the order a canvas had
    const now = {
      ...standIn.props,
      postprocessing: { ...standIn.props.postprocessing, priority: { sharpening: -30 } },
    };
    expect(propsOfLook(read, now).postprocessing?.priority).toEqual({});
    // the engine resetting the canvas to the defaults (an empty order): the look reads the effects' own order
    await q!.commands.run('canvas.set', { look: { effectOrder: { sharpening: -30 } } });
    q!.host.engine.setCanvas3DProps({ postprocessing: { ...standIn.props.postprocessing, priority: {} } });
    await q!.settle();
    const own: Record<string, number> = {};
    for (const e of DefaultCanvasEffects) if ('stage' in e) own[e.id] = e.order;
    expect(q!.models.canvas.look().value.effectOrder).toEqual(own);
  });
});
