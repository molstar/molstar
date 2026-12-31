/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import type { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { Task } from '@molstar/core/task';
import { Shape } from '@molstar/model/model/shape';
import { addSphere } from '../../geo/geometry/mesh/builder/sphere.js';
import { MeshBuilder } from '../../geo/geometry/mesh/mesh-builder.js';
import { Mesh } from '../../geo/geometry/mesh/mesh.js';
import { createStubDevice } from '../../gl/_test/stub-gpu.js';
import { LodView } from '../../gl/renderable.js';
import { createWebGPUContext } from '../../gl/webgpu/context.js';
import { assign_position } from '../../gl/webgl/shader/chunks/assign-position.glsl.js';
import { assign_site_color } from '../../gl/webgl/shader/chunks/assign-site-color.glsl.js';
import { points_vert } from '../../gl/webgl/shader/points.vert.js';
import { text_vert } from '../../gl/webgl/shader/text.vert.js';
import { assign_site_color_wgsl } from '../../gl/webgpu/shader/chunks/site-color.wgsl.js';
import { mesh_wgsl } from '../../gl/webgpu/shader/mesh.wgsl.js';
import { points_wgsl } from '../../gl/webgpu/shader/points.wgsl.js';
import { text_wgsl } from '../../gl/webgpu/shader/text.wgsl.js';
import { tubes_wgsl } from '../../gl/webgpu/shader/tubes.wgsl.js';
import { ShapeRepresentation } from '../../repr/shape/representation.js';
import { Canvas3D, Canvas3DContext, Canvas3DParams } from '../canvas3d.js';
import { OverlayCamera } from '../helper/overlay-helper.js';
import { ScaleLine } from '../helper/scale-line.js';
import { DefaultPasses } from '../passes/default-passes.js';
import { ImagePass } from '../passes/image.js';

// The scale a view is shown at (`Canvas3D.setShownScale`, canvas.md §4), on a device that accepts every call: what is
// set for the frames, picks and images, not their pixels

const Size = 64;
/** the side of a ray's pick: a pixel and the padding (`Canvas3DParams.pickPadding`) about it */
const RaySize = 1 + 2 * PD.getDefaultValues(Canvas3DParams).pickPadding;

/** A sphere, `screenSize` CSS pixels a unit where given */
async function createSphere(screenSize = 0) {
  const state = MeshBuilder.createState(256, 256);
  addSphere(state, Vec3.create(0, 0, 0), 1, 1);
  const shape = Shape.create(
    'sphere',
    {},
    MeshBuilder.getMesh(state),
    () => Color(0x3f7fbf),
    () => 1,
    () => '',
    1,
  );
  const repr = ShapeRepresentation((_: unknown, s: Shape<Mesh>) => s, Mesh.Utils);
  await repr.createOrUpdate({ screenSize }, shape).run();
  return repr;
}

type Uniforms = { [name: string]: ValueCell<number> };

/** Views on one context, each with a sphere in its scene and a screen-sized one in its overlay */
async function setup(count = 1) {
  const device = createStubDevice();
  const graphics = createWebGPUContext(device, {
    width: Size,
    height: Size,
    drawsInBundles: true,
    fragDepthInBundles: true,
    viewportOutsideTarget: true,
  });
  const context = Canvas3DContext.fromGraphicsWithoutCanvas(
    graphics,
    new DefaultAssetManager(),
    {},
    { passes: DefaultPasses },
  );
  const { camera, multiSample, illumination } = PD.getDefaultValues(Canvas3DParams);
  // no helpers: the scale line draws text, which Node has no canvas for
  const off = { name: 'off' as const, params: {} };
  const bindings = vi.spyOn(graphics, 'createGlobalBindings');
  const views: { canvas: Canvas3D; uniforms: Uniforms; frame: () => boolean; pick: () => void }[] = [];
  let time = 0;
  for (let i = 0; i < count; ++i) {
    const canvas = Canvas3D.create(context, {
      camera: { ...camera, helper: { axes: off, scale: off } },
      multiSample: { ...multiSample, mode: 'off' },
      illumination: { ...illumination, enabled: false },
    });
    canvas.setAttribs({ warmUp: false });
    const uniforms = Object.fromEntries(bindings.mock.lastCall![1] as [string, ValueCell<number>][]);
    canvas.add(await createSphere());
    const gizmo = await createSphere(10);
    gizmo.setState({ layer: 'overlay' });
    canvas.add(gizmo);
    canvas.commit(true);
    canvas.requestCameraReset({ durationMs: 0 });
    /** the next tick; whether it drew */
    const frame = () => {
      let drew = false;
      const sub = canvas.frameDrawn.subscribe(() => (drew = true));
      canvas.tick((time += 1000) as now.Timestamp, { isSynchronous: true });
      sub.unsubscribe();
      return drew;
    };
    const pick = () => void canvas.asyncIdentify(Vec2.create(Size / 2, Size / 2));
    views.push({ canvas, uniforms, frame, pick });
  }
  const settle = async () => {
    for (let i = 0; i < 12; ++i) {
      for (const v of views) v.frame();
      await graphics.resources.pending.whenReady();
    }
  };
  await settle();
  const dispose = () => {
    for (const v of views) v.canvas.dispose();
    context.dispose();
  };
  return { device, graphics, context, views, settle, dispose };
}

type Setup = Awaited<ReturnType<typeof setup>>;

let s: Setup;
afterEach(() => {
  s?.dispose();
  vi.restoreAllMocks();
});

/** What a frame of `v` is drawn with, then a pick of it */
function followers(v: Setup['views'][number]) {
  const overlay = vi.spyOn(OverlayCamera.prototype, 'update');
  const scaleLine = vi.spyOn(ScaleLine.prototype, 'update');
  const lod = vi.spyOn(LodView, 'set');
  let ratio = 0;
  let occlusion = 0;
  const started = v.canvas.frameStarted.subscribe((f) => {
    ratio = f.pixelRatio;
    occlusion = s.context.passes.draw.postprocessing.screenScale;
  });
  v.canvas.requestDraw();
  expect(v.frame()).toBe(true);
  started.unsubscribe();
  const { uPixelRatio, uCssHeight, uDrawnCssHeight } = v.uniforms;
  const frame = {
    ratio,
    occlusion,
    pixels: uPixelRatio.ref.value,
    cssHeight: uCssHeight.ref.value,
    drawnCssHeight: uDrawnCssHeight?.ref.value,
    scaleLine: scaleLine.mock.lastCall![1],
    overlay: overlay.mock.lastCall![2],
  };
  v.pick();
  const pick = { pixels: uPixelRatio.ref.value, cssHeight: uCssHeight.ref.value, overlay: overlay.mock.lastCall![2] };
  v.canvas.asyncIdentify(Ray3D.create(Vec3.create(0, 0, 50), Vec3.create(0, 0, -1)));
  const ray = uPixelRatio.ref.value;
  const lodHeights = [...new Set(lod.mock.calls.map((c) => c[2]))].sort((a, b) => a - b);
  for (const spy of [overlay, scaleLine, lod]) spy.mockRestore();
  return { frame, pick, ray, lodHeights };
}

/** The followers' values at `scale`, `pickRatio` the pick's own */
function expected(scale: number, pickRatio: number) {
  return {
    frame: {
      ratio: scale,
      occlusion: scale,
      pixels: scale,
      cssHeight: Size / scale,
      drawnCssHeight: Size,
      scaleLine: scale,
      overlay: scale,
    },
    pick: { pixels: pickRatio * scale, cssHeight: Size / scale, overlay: scale },
    // a ray's pixel is a CSS pixel
    ray: scale,
    // the levels of detail go by the pixels drawn
    lodHeights: [RaySize, Size],
  };
}

describe('the shown scale', () => {
  beforeEach(async () => {
    s = await setup(2);
  });

  it('1 is the default and changes no value; what counts CSS pixels follows another, the levels of detail not', () => {
    const [v] = s.views;
    const { pickRatio } = s.context.passes.pick;
    expect(v.canvas.shownScale).toBe(1);
    expect(followers(v)).toEqual(expected(1, pickRatio));
    for (const scale of [2, 0.5, 0.12, 1]) {
      v.canvas.setShownScale(scale);
      expect(v.canvas.shownScale).toBe(scale);
      expect(followers(v)).toEqual(expected(scale, pickRatio));
    }
  });

  it('is of the view: two on one context, drawn and picked in turn, each with its own', () => {
    const [a, b] = s.views;
    const { pickRatio } = s.context.passes.pick;
    a.canvas.setShownScale(0.5);
    b.canvas.setShownScale(2);
    for (let i = 0; i < 2; ++i) {
      expect(followers(a)).toEqual(expected(0.5, pickRatio));
      expect(followers(b)).toEqual(expected(2, pickRatio));
    }
    // set, not drawn yet: nothing of the other's
    a.canvas.setShownScale(4);
    expect(followers(b)).toEqual(expected(2, pickRatio));
  });

  it('asks for a frame where it changes, for none at the same value, and ignores what is no scale', () => {
    const [{ canvas, frame }] = s.views;
    expect(frame()).toBe(false);
    canvas.setShownScale(1);
    expect(canvas.wantsFrames).toBe(false);
    canvas.setShownScale(0.5);
    expect(canvas.wantsFrames).toBe(true);
    expect(frame()).toBe(true);
    expect(frame()).toBe(false);
    for (const none of [0.5, 0, -1, Number.NaN, Number.POSITIVE_INFINITY]) {
      canvas.setShownScale(none);
      expect(canvas.shownScale).toBe(0.5);
      expect(canvas.wantsFrames).toBe(false);
    }
  });

  it('is in no props', () => {
    const [{ canvas }] = s.views;
    const before = JSON.stringify(canvas.props);
    canvas.setShownScale(0.5);
    expect(JSON.stringify(canvas.props)).toBe(before);
  });

  it('a zoom through scales makes no texture and no pipeline', () => {
    const [{ canvas, frame }] = s.views;
    frame();
    const made = (['createTexture', 'createShaderModule', 'createRenderPipelineAsync'] as const).map((k) =>
      vi.spyOn(s.device, k),
    );
    for (const scale of [0.9, 0.5, 0.12, 0.7, 1.5, 3]) {
      canvas.setShownScale(scale);
      expect(frame()).toBe(true);
    }
    for (const m of made) expect(m).not.toHaveBeenCalled();
  });
});

describe('an image of a view', () => {
  beforeEach(async () => {
    s = await setup();
  });

  /** what an image of `size` is drawn with, and the canvas's height its tiles' reach counts by */
  async function image(size: number) {
    const [{ canvas, uniforms }] = s.views;
    const off = { name: 'off' as const, params: {} };
    const { multiSample } = PD.getDefaultValues(Canvas3DParams);
    const pass = canvas.getImagePass({
      cameraHelper: { axes: off, scale: off },
      multiSample: { ...multiSample, mode: 'off' },
      overlay: true,
    });
    const overlay = vi.spyOn(OverlayCamera.prototype, 'update');
    const reach = vi.spyOn(ImagePass, 'tileReach');
    await Task.create('image', (runtime) => pass.getPixels(runtime, size, size)).run();
    const read = {
      pixels: uniforms.uPixelRatio.ref.value,
      cssHeight: uniforms.uCssHeight.ref.value,
      drawnCssHeight: uniforms.uDrawnCssHeight?.ref.value,
      layerScale: uniforms.uLayerScale.ref.value,
      overlay: overlay.mock.lastCall![2],
      canvasHeight: reach.mock.lastCall![2].canvasHeight,
    };
    overlay.mockRestore();
    reach.mockRestore();
    return read;
  }

  /** the Å a CSS pixel covers per Å from the camera of a view `height` CSS pixels high */
  const layerScale = (height: number) =>
    expect.closeTo((2 * Math.tan(s.views[0].canvas.camera.state.fov / 2)) / height, 6);

  it('twice the canvas draws fixed-size labels and gizmos twice the pixels, their share of the canvas', async () => {
    const at1 = await image(Size);
    expect(at1).toEqual({
      pixels: 1,
      cssHeight: Size,
      drawnCssHeight: Size,
      layerScale: layerScale(Size),
      overlay: 1,
      canvasHeight: Size,
    });
    const at2 = await image(2 * Size);
    // a CSS pixel is `size / cssHeight` of the image's
    expect((2 * Size) / at2.cssHeight).toBe(2);
    expect(at2).toEqual({
      pixels: 2,
      cssHeight: Size,
      drawnCssHeight: 2 * Size,
      layerScale: layerScale(Size),
      overlay: 2,
      canvasHeight: Size,
    });
  });

  it('counts by the laid-out height of a scaled view, its tiles too', async () => {
    const [{ canvas, frame }] = s.views;
    canvas.setShownScale(0.5);
    // the canvas's 64 px show a view laid out 128 high: the image as of that view whole
    expect(await image(2 * Size)).toEqual({
      pixels: 1,
      cssHeight: 2 * Size,
      drawnCssHeight: 2 * Size,
      layerScale: layerScale(2 * Size),
      overlay: 1,
      canvasHeight: 2 * Size,
    });
    // the canvas's next frame its own again
    canvas.requestDraw();
    frame();
    expect(s.views[0].uniforms.uCssHeight.ref.value).toBe(2 * Size);
  });

  it('smaller than the canvas keeps the drawn pixels for the levels', async () => {
    const small = await image(Size / 4);
    expect(small).toMatchObject({ cssHeight: Size, drawnCssHeight: Size / 4 });
  });
});

describe('the CSS height a shader reads', () => {
  const siteColorWgsl = assign_site_color_wgsl('0', '1.0', '1.0');
  const names = (source: string) => [...new Set(source.match(/\bu(Drawn)?CssHeight\b/g))];

  it("is the view's for what is sized in its CSS pixels", () => {
    for (const source of [assign_position, text_vert, points_vert, mesh_wgsl, text_wgsl, points_wgsl]) {
      expect(names(source)).toEqual(['uCssHeight']);
    }
  });

  it('is the drawn for the far tubes (a pixel at least) and the site colors (by size on screen)', () => {
    for (const source of [tubes_wgsl, assign_site_color, siteColorWgsl]) {
      expect(names(source)).toEqual(['uDrawnCssHeight']);
    }
  });

  /** A shader's own expression, run as the shader would with the renderer's `uniforms` (`names` its other inputs) */
  function evaluate(expression: string, uniforms: Uniforms, names: { [name: string]: unknown }): number {
    const all: { [name: string]: unknown } = {
      uProjection: [[], [0, ProjectionYY]],
      uCssHeight: uniforms.uCssHeight.ref.value,
      uDrawnCssHeight: uniforms.uDrawnCssHeight?.ref.value,
      ...names,
    };
    // biome-ignore lint/nursery/noImpliedEval: the shader's own expression, run as the shader would
    const f = new Function(...Object.keys(all), `return ${expression.replaceAll('uGlobal.', '')};`);
    return f(...Object.values(all));
  }
  const ProjectionYY = 2.4;
  const Depth = 50;
  const Radius = 1.7;
  const cssPixelSize = (depth: number, ortho: boolean, yy: number, height: number) =>
    (ortho ? 2 : 2 * depth) / (yy * height);

  /** The least width of a far tube in pixels of a target `height` high, a sphere's radius the site colors go by */
  function levels(uniforms: Uniforms, height: number) {
    const tube = tubes_wgsl.match(/let farPixel = ([^;]+);/)![1];
    const pixel = evaluate(tube, uniforms, { cssPixelSize, viewAt: { z: -Depth }, ortho: false });
    const names = { siteColorRadius: Radius, siteColorDepth: Depth };
    const sites = [
      evaluate(siteColorWgsl.match(/let siteColorPixels = ([^;]+);/)![1], uniforms, names),
      evaluate(assign_site_color.match(/float siteColorPixels = ([^;]+);/)![1], uniforms, names),
    ];
    return { tube: (pixel * ProjectionYY * height) / (2 * Depth), sites };
  }

  /** a pixel; the radius in pixels of the target */
  function expectToday(uniforms: Uniforms, height: number) {
    const { tube, sites } = levels(uniforms, height);
    expect(tube).toBeCloseTo(1, 9);
    for (const site of sites) expect(site).toBeCloseTo((Radius * ProjectionYY * height) / (2 * Depth), 9);
  }

  it('leaves the far tubes and the site colors as they are at 0.12', async () => {
    s = await setup();
    const [{ canvas, uniforms, frame }] = s.views;
    expectToday(uniforms, Size);
    canvas.setShownScale(0.12);
    expect(frame()).toBe(true);
    expect(uniforms.uCssHeight.ref.value).toBeCloseTo(Size / 0.12, 9);
    expectToday(uniforms, Size);
  });

  it('leaves them in an image smaller than the canvas', async () => {
    s = await setup();
    const [{ canvas, uniforms }] = s.views;
    const off = { name: 'off' as const, params: {} };
    const pass = canvas.getImagePass({ cameraHelper: { axes: off, scale: off } });
    pass.setSize(Size / 4, Size / 4);
    await Task.create('image', (runtime) => pass.render(runtime)).run();
    expectToday(uniforms, Size / 4);
  });
});
