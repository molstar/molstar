/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Developed in collaboration with Anyfold <https://anyfold.ai/>
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams, type Canvas3DProps, type PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { afterEach, describe, expect, it } from 'vitest';
import { expectOk, headlessViewer } from '../../../_test/harness.js';
import { DefaultPrismViewerSpec } from '../../../default-spec.js';
import { createPrismViewerHeadless } from '../../../headless.js';
import type { PrismViewer } from '../../../viewer.js';
import { CanvasSettingsFeature } from '../index.js';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import {
  type CanvasSection,
  CanvasSections,
  canvasSectionDisabled,
  canvasSectionParams,
  sectionParams,
  sectionProps,
  sectionValues,
} from '../operations.js';

/** An effect not built in, as an extension's */
const Glow: ScreenEffect = {
  id: 'glow',
  param: PD.MappedStatic('off', {
    on: PD.Group({ strength: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }) }),
    off: PD.Group({}),
  }),
  stage: 'look',
  order: 0,
  reads: [],
  programs: [],
  isEnabled: (p) => p.name === 'on',
  create: () => ({ plan() {}, setSize() {}, getByteCount: () => 0, dispose() {} }),
};

// The `canvas-settings` feature (viewer-spec.md §3.1): its operations on a stand-in canvas (there is no WebGL here).

/** Merges a partial change into props, as Canvas3D's `setProps` does for these fields. */
function merge(target: any, change: any) {
  for (const [k, v] of Object.entries(change)) {
    if (v === undefined) continue;
    if (
      v &&
      typeof v === 'object' &&
      !Array.isArray(v) &&
      !('name' in v) &&
      target[k] &&
      typeof target[k] === 'object'
    ) {
      merge(target[k], v);
    } else target[k] = v;
  }
}

let open: PrismViewer | undefined;
afterEach(async () => {
  await open?.dispose();
  open = undefined;
});

/** A viewer whose host says it has a canvas, and a stand-in canvas that keeps props. */
async function withCanvas(): Promise<{ v: PrismViewer; props: Canvas3DProps; sets: PartialCanvas3DProps[] }> {
  const v = await createPrismViewerHeadless({ spec: DefaultPrismViewerSpec(), modules: ['canvas', 'files'] });
  open = v;
  // A copy: the defaults' objects are the params' own.
  const props = structuredClone(PD.getDefaultValues(Canvas3DParams)) as Canvas3DProps;
  const sets: PartialCanvas3DProps[] = [];
  // As Canvas3D: what `props` gives is a copy (a checkpoint holding it must not see later changes).
  Object.defineProperty(v.plugin, 'canvas3d', {
    value: {
      get props() {
        return structuredClone(props);
      },
      setProps: (c: PartialCanvas3DProps) => merge(props, structuredClone(c)),
      dispose() {},
    },
    configurable: true,
  });
  v.plugin.setCanvas3DProps = (change) => {
    sets.push(change);
    merge(props, change);
  };
  return { v, props, sets };
}

describe('canvas settings', () => {
  it('is in the default spec: its operations in the canvas area, and its commands', async () => {
    const v = await headlessViewer();
    for (const id of ['canvas.settings', 'canvas.lighting', 'canvas.camera', 'canvas.clipping']) {
      expect(v.api.describe(id)).toBeDefined();
    }
    expect(v.api.canvas.lighting).toBeDefined();
    expect(v.managers.commands.get('canvas.lighting')).toBeDefined();
    // Illumination is the lighting's switch; its one-click command runs canvas.lighting.
    expect(v.api.describe('canvas.illumination')).toBeUndefined();
    expect(v.managers.commands.get('canvas.illumination')).toBeDefined();
    // No canvas, nothing to change.
    expect(await v.api.canvas.lighting!({ shadow: { name: 'on' } })).toMatchObject({ ok: false, code: 'unavailable' });
  });

  it('turns lighting effects on and off, as one step; already so when they are', async () => {
    const { v, props } = await withCanvas();
    expect(props.postprocessing.shadow.name).toBe('off');
    expectOk(await v.api.canvas.lighting!({ shadow: { name: 'on' }, fog: { name: 'off' } }));
    expect(props.postprocessing.shadow.name).toBe('on');
    expect(props.cameraFog.name).toBe('off');
    const again = await v.api.canvas.lighting!({ shadow: { name: 'on' }, fog: { name: 'off' } });
    expect(again).toMatchObject({ ok: true, unchanged: true });
    const none = await v.api.canvas.lighting!({});
    expect(none, JSON.stringify(none)).toMatchObject({ ok: false, code: 'invalid' });
    // On with settings: the given ones set, the rest kept; a wrong name or setting is refused.
    expectOk(await v.api.canvas.lighting!({ shadow: { name: 'on', params: { steps: 3 } } }));
    expect((props.postprocessing.shadow.params as { steps: number }).steps).toBe(3);
    expect(await v.api.canvas.lighting!({ shadow: { name: 'maybe' } as never })).toMatchObject({
      ok: false,
      code: 'invalid',
    });
    expect(await v.api.canvas.lighting!({ shadow: { name: 'on', params: { nope: 1 } } as never })).toMatchObject({
      ok: false,
      code: 'invalid',
    });
  });

  it('edits the effects not built in through the Effects section: their params those of the effects listed', async () => {
    const { v, props } = await withCanvas();
    const effects = v.plugin.canvas3dEffects;
    expect(sectionParams('effects', effects)).toEqual({});
    effects.add(Glow);
    try {
      const params = sectionParams('effects', effects);
      expect(Object.keys(params)).toEqual(['glow']);
      expect(params.glow).toBe(Glow.param);
      // the same object while the list is the same
      expect(sectionParams('effects', effects)).toBe(params);
      // the built-in sections' fixed
      expect(sectionParams('lighting', effects)).toBe(CanvasSections.lighting.params);

      const on = { name: 'on', params: { strength: 2 } };
      expectOk(await v.api.run('canvas.settings', { section: 'effects', values: { glow: on } }));
      expect((props.postprocessing as Record<string, unknown>).glow).toEqual(on);
      expect(sectionValues('effects', props, params)).toEqual({ glow: on });
      // a stray key in the props (MVS's camera reset brings some): not of the section, the section still edited
      Object.assign(props.postprocessing, { camera: { mode: 'perspective' } });
      expect(sectionValues('effects', props, params)).toEqual({ glow: on });
      const off = { name: 'off', params: {} };
      expectOk(await v.api.run('canvas.settings', { section: 'effects', values: { glow: off } }));
      expect((props.postprocessing as Record<string, unknown>).glow).toEqual(off);
      expectOk(await v.api.run('canvas.settings', { section: 'effects', values: { glow: on } }));
      expect(await v.api.run('canvas.settings', { section: 'effects', values: { glow: on } })).toMatchObject({
        ok: true,
        unchanged: true,
      });
      // a mapped value given without its params, or with part of them: completed (the effects read every param)
      expectOk(await v.api.run('canvas.settings', { section: 'effects', values: { glow: { name: 'off' } } }));
      expectOk(await v.api.run('canvas.settings', { section: 'effects', values: { glow: { name: 'on' } } }));
      expect((props.postprocessing as Record<string, unknown>).glow).toEqual({ name: 'on', params: { strength: 1 } });
      expectOk(await v.api.run('canvas.settings', { section: 'effects', values: { glow: on } }));
      expectOk(
        await v.api.run('canvas.settings', { section: 'effects', values: { glow: { name: 'on', params: {} } } }),
      );
      expect((props.postprocessing as Record<string, unknown>).glow).toEqual(on);
      // a built-in effect, or one not listed: not of the section
      expect(
        await v.api.run('canvas.settings', { section: 'effects', values: { dof: { name: 'off', params: {} } } }),
      ).toMatchObject({ ok: false, code: 'invalid' });
    } finally {
      effects.remove(Glow);
    }
    expect(sectionParams('effects', effects)).toEqual({});
  });

  it('edits an underlay (a background drawn by a shader) in the Background section, not the Effects section', async () => {
    const { v, props } = await withCanvas();
    const effects = v.plugin.canvas3dEffects;
    const Sky: ScreenEffect = { ...Glow, id: 'sky', stage: 'optics', underlay: true };
    expect(sectionParams('background', effects)).toBe(CanvasSections.background.params);
    effects.add(Sky);
    effects.add(Glow);
    try {
      const params = sectionParams('background', effects);
      expect(Object.keys(params)).toEqual([...Object.keys(CanvasSections.background.params), 'sky']);
      expect(sectionParams('background', effects)).toBe(params);
      expect(Object.keys(sectionParams('effects', effects))).toEqual(['glow']);

      const on = { name: 'on', params: { strength: 2 } };
      expect(sectionValues('background', props, params).sky).toEqual(Sky.param.defaultValue);
      expectOk(await v.api.run('canvas.settings', { section: 'background', values: { sky: on } }));
      expect((props.postprocessing as Record<string, unknown>).sky).toEqual(on);
      expect(sectionValues('background', props, params)).toMatchObject({
        sky: on,
        style: props.postprocessing.background,
      });
      // the fixed fields as they were
      expect(sectionProps('background', sectionValues('background', props, params))).toMatchObject({
        renderer: { backgroundColor: props.renderer.backgroundColor },
        postprocessing: { background: props.postprocessing.background, sky: on },
      });
    } finally {
      effects.remove(Glow);
      effects.remove(Sky);
    }
    expect(sectionParams('background', effects)).toBe(CanvasSections.background.params);
  });

  it("refuses to change an effect not built in that the device can't draw, the reason given", async () => {
    const { v, props } = await withCanvas();
    const effects = v.plugin.canvas3dEffects;
    // the effect's program has no source for the backend (WGSL only, on WebGL)
    const Unsupported: ScreenEffect = { ...Glow, programs: [ShaderCode('glow')] };
    effects.add(Unsupported);
    try {
      Object.assign(v.plugin.canvas3d!, {
        graphics: { capabilities: { backend: 'webgl' }, isProgramSupported: (c: ShaderCode) => c.name !== 'glow' },
      });
      const on = { name: 'on', params: { strength: 2 } };
      const refused = await v.api.run('canvas.settings', { section: 'effects', values: { glow: on } });
      expect(refused).toMatchObject({ ok: false, code: 'unavailable' });
      expect((refused as { message: string }).message).toBe(
        "This device can't draw glow: not supported by the graphics backend (webgl).",
      );
      // not turned on (the canvas turned it off as one it can't draw)
      expect((props.postprocessing as unknown as Record<string, { name: string } | undefined>).glow?.name).not.toBe(
        'on',
      );
    } finally {
      effects.remove(Unsupported);
    }
  });

  it('hides the effects the canvas does not draw and refuses to change them, their values kept', async () => {
    const { v, props } = await withCanvas();
    const effects = v.plugin.canvas3dEffects;
    const shadow = effects.get('shadow')!;
    expect(shadow).toBeDefined();
    expect(canvasSectionParams('lighting', effects.ids)).toBe(CanvasSections.lighting.params);
    effects.remove('shadow');
    try {
      const params = canvasSectionParams('lighting', effects.ids);
      expect(params.shadow.isHidden).toBe(true);
      expect(params.outline.isHidden).toBeFalsy();
      // The same object for the same effects: a form is made again only when they change.
      expect(canvasSectionParams('lighting', [...effects.ids])).toBe(params);
      expect(canvasSectionParams('advanced', effects.ids)).toBe(CanvasSections.advanced.params);

      expect(await v.api.canvas.lighting!({ shadow: { name: 'on' } })).toMatchObject({
        ok: false,
        code: 'unavailable',
        message: 'This viewer does not draw shadows.',
      });
      expectOk(await v.api.canvas.lighting!({ shadow: { name: 'off' }, fog: { name: 'off' } }));
      // The card sends its whole section, the hidden value as it was: applied; a change of it refused.
      const values = sectionValues('lighting', props);
      expectOk(
        await v.api.run('canvas.settings', {
          section: 'lighting',
          values: { ...values, fog: { name: 'on', params: {} } },
        }),
      );
      const on = {
        name: 'on',
        params: PD.getDefaultValues((CanvasSections.lighting.params.shadow as any).map('on').params),
      };
      expect(await v.api.run('canvas.settings', { section: 'lighting', values: { shadow: on } })).toMatchObject({
        ok: false,
        code: 'unavailable',
      });
      expect(props.postprocessing.shadow.name).toBe('off');
    } finally {
      effects.add(shadow);
    }
  });

  it('sets illumination, the camera and clipping', async () => {
    const { v, props } = await withCanvas();
    expectOk(await v.api.canvas.lighting!({ illumination: { name: 'on' } }));
    expect(props.illumination.enabled).toBe(true);
    expect(await v.api.canvas.lighting!({ illumination: { name: 'on' } })).toMatchObject({ ok: true, unchanged: true });
    expectOk(await v.api.canvas.camera!({ mode: 'orthographic' }));
    expect(props.camera.mode).toBe('orthographic');
    expectOk(await v.api.canvas.clipping!({ clip: 50, far: false }));
    expect(props.cameraClipping).toMatchObject({ radius: 50, far: false });
    expect(await v.api.canvas.clipping!({ clip: 50, far: false })).toMatchObject({ ok: true, unchanged: true });
    // An absent value is kept (api.md §1): far stays off when only the clip changes.
    expectOk(await v.api.canvas.clipping!({ clip: 20 }));
    expect(props.cameraClipping).toMatchObject({ radius: 20, far: false });
    // A field of view below 10° is refused; the same again is already so.
    expect(await v.api.canvas.camera!({ fov: 5 })).toMatchObject({ ok: false, code: 'invalid' });
    expectOk(await v.api.canvas.camera!({ fov: 10 }));
    expect(props.camera.fov).toBe(10);
    expect(await v.api.canvas.camera!({ fov: 10 })).toMatchObject({ ok: true, unchanged: true });
  });

  it("applies a card section's values, and reads them back", async () => {
    const { v, props } = await withCanvas();
    expectOk(await v.api.run('canvas.settings', { section: 'background', values: { transparent: true } }));
    expect(props.transparentBackground).toBe(true);
    const same = await v.api.run('canvas.settings', { section: 'background', values: { transparent: true } });
    expect(same).toMatchObject({ ok: true, unchanged: true });
    // Every section's values map to props and back.
    const defaults = structuredClone(PD.getDefaultValues(Canvas3DParams)) as Canvas3DProps;
    for (const section of Object.keys(CanvasSections) as CanvasSection[]) {
      const values = sectionValues(section, defaults);
      const back = structuredClone(defaults);
      merge(back, sectionProps(section, values));
      expect(sectionValues(section, back)).toEqual(values);
    }
  });

  it('checks the values of a section before it sets them', async () => {
    const { v, sets } = await withCanvas();
    const run = (section: string, values: Record<string, unknown>) =>
      v.api.run('canvas.settings', { section, values } as never);
    expect(await run('lighting', { occlusion: true })).toMatchObject({ ok: false, code: 'invalid' });
    expect(await run('lighting', { nope: 1 })).toMatchObject({ ok: false, code: 'invalid' });
    expect(await run('background', { transparent: 'yes' })).toMatchObject({ ok: false, code: 'invalid' });
    expect(sets).toEqual([]);
    expectOk(await run('lighting', { fog: { name: 'off', params: {} } }));
  });

  it("sets the direct volumes' resolution in the advanced section, within its range", async () => {
    const { v, props } = await withCanvas();
    const run = (volumeResolutionScale: number) =>
      v.api.run('canvas.settings', { section: 'advanced', values: { volumeResolutionScale } });
    const full = await run(1);
    expectOk(full);
    expect(props.volumeResolutionScale).toBe(1);
    expect(full.did).toBe('Changed the advanced settings: Volume resolution 1.');
    expect(await run(0.1)).toMatchObject({ ok: false, code: 'invalid' });
    expect(props.volumeResolutionScale).toBe(1);
  });

  it('names the changed fields in words', async () => {
    const { v } = await withCanvas();
    const bg = await v.api.run('canvas.settings', {
      section: 'background',
      values: { color: 0xffffff, transparent: true },
    });
    expectOk(bg);
    expect(bg.did).toBe('Changed the background settings: Background white, Transparent background on.');
    const shadowOn = (Canvas3DParams.postprocessing.params.shadow as PD.Mapped<any>).map('on') as PD.Group<any>;
    const light = await v.api.run('canvas.settings', {
      section: 'lighting',
      values: { shadow: { name: 'on', params: PD.getDefaultValues(shadowOn.params) } },
    });
    expectOk(light);
    expect(light.did).toBe('Changed the lighting settings: Shadows on.');
  });

  it('is only for built-in features', async () => {
    const { builtIn: _, ...outside } = CanvasSettingsFeature;
    await expect(headlessViewer({ extensions: [{ ...outside, id: 'outside' }] })).rejects.toThrow(/only the viewer/);
  });

  it('makes each change one step, nothing when already so, and Undo restores the canvas', async () => {
    const { v, props } = await withCanvas();
    const steps = () => v.managers.history.steps.value.length;
    const before = structuredClone(props);
    expectOk(await v.api.canvas.lighting!({ shadow: { name: 'on' } }));
    expectOk(await v.api.canvas.lighting!({ illumination: { name: 'on' } }));
    expectOk(await v.api.canvas.camera!({ mode: 'orthographic' }));
    expectOk(await v.api.canvas.clipping!({ clip: 30 }));
    expectOk(await v.api.run('canvas.settings', { section: 'background', values: { transparent: true } }));
    expect(steps()).toBe(5);
    await v.api.canvas.lighting!({ illumination: { name: 'on' } });
    expect(steps()).toBe(5);
    for (let i = 0; i < 5; i++) expectOk(await v.api.history.undo());
    expect(props.postprocessing.shadow.name).toBe(before.postprocessing.shadow.name);
    expect(props.illumination.enabled).toBe(before.illumination.enabled);
    expect(props.camera.mode).toBe(before.camera.mode);
    expect(props.cameraClipping.radius).toBe(before.cameraClipping.radius);
    expect(props.transparentBackground).toBe(before.transparentBackground);
  });

  /** A stand-in canvas context that keeps its display range */
  function withContext(v: PrismViewer) {
    const context = {
      props: { displayRange: 'standard' as string },
      setProps(p: { displayRange?: string }) {
        Object.assign(context.props, p);
      },
      dispose() {},
    };
    Object.defineProperty(v.plugin, 'canvas3dContext', { value: context, configurable: true });
    return context;
  }

  it("sets a light mode's preset only where the mode changes: another writer's colour space and tone mapping kept", async () => {
    const { v, props, sets } = await withCanvas();
    const context = withContext(v);
    expectOk(await v.api.run('canvas.settings', { section: 'lighting', values: { light: 'natural' } }));
    expect(props.renderer.colorSpace).toBe('linear');
    expect(props.postprocessing.toneMapping.name).toBe('on');
    expect(context.props.displayRange).toBe('standard');
    // the whole section sent again, the mode as it is, another field changed: the preset not set again
    const values = sectionValues('lighting', props, undefined, 'standard');
    expect(values.light).toBe('natural');
    sets.length = 0;
    expectOk(
      await v.api.run('canvas.settings', {
        section: 'lighting',
        values: { ...values, fog: { name: 'off', params: {} } },
      }),
    );
    expect(sets).toHaveLength(1);
    expect(sets[0].renderer).toBeUndefined();
    expect(sets[0].postprocessing?.toneMapping).toBeUndefined();
  });

  it('undoes a light mode change with its display range', async () => {
    const { v, props } = await withCanvas();
    const context = withContext(v);
    expectOk(await v.api.run('canvas.settings', { section: 'lighting', values: { light: 'natural' } }));
    expectOk(await v.api.run('canvas.settings', { section: 'lighting', values: { light: 'hdr' } }));
    expect(context.props.displayRange).toBe('auto');
    expectOk(await v.api.history.undo());
    expect(context.props.displayRange).toBe('standard');
    expect(props.renderer.colorSpace).toBe('linear');
    expectOk(await v.api.history.redo());
    expect(context.props.displayRange).toBe('auto');
    expectOk(await v.api.history.undo());
    expectOk(await v.api.history.undo());
    expect(context.props.displayRange).toBe('standard');
    expect(props.renderer.colorSpace).toBe('display');
  });

  it("hides the passes the context does not compose, refusing them; disables what the device can't draw", async () => {
    const { v, props } = await withCanvas();
    const passes = v.plugin.canvas3dPasses;
    const kinds = ['illumination', 'multiSample', 'volume'];
    expect(canvasSectionParams('advanced', undefined, kinds)).toBe(CanvasSections.advanced.params);
    const illumination = passes.get('illumination')!;
    passes.remove({ illumination });
    try {
      const params = canvasSectionParams('advanced', undefined, ['multiSample', 'volume']);
      expect(params.illumination.isHidden).toBe(true);
      expect(params.multiSample.isHidden).toBeFalsy();
      expect(await v.api.canvas.lighting!({ illumination: { name: 'on' } })).toMatchObject({
        ok: false,
        code: 'unavailable',
        message: 'This viewer does not draw illumination.',
      });
      expect(props.illumination.enabled).toBe(false);
    } finally {
      passes.add({ illumination });
    }

    // composed, the device without what tracing needs: disabled with the reason, turning it on refused
    expect(canvasSectionDisabled('advanced', { illumination: 'not supported by this device (missing x)' })).toEqual({
      illumination: 'Not supported by this device (missing x).',
    });
    expect(canvasSectionDisabled('lighting', { occlusion: 'not supported by the graphics backend (webgl)' })).toEqual({
      occlusion: 'Not supported by the graphics backend (webgl).',
    });
    Object.assign(v.plugin.canvas3d!, {
      graphics: { capabilities: { backend: 'webgl' }, isProgramSupported: () => true },
    });
    const refused = await v.api.canvas.lighting!({ illumination: { name: 'on' } });
    expect(refused).toMatchObject({ ok: false, code: 'unavailable' });
    expect((refused as { message: string }).message).toMatch(/^This device can't draw illumination: not supported/);
    expect(props.illumination.enabled).toBe(false);
  });
});
