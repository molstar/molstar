/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The device's settings (plugin › Canvas › Look and device): `plugin.models.settings`'s `device` area, a preference,
// never in a session, never undone (`settings.set { area: 'device' }`). What the engine takes is applied to each view
// as it attaches and on each change; the backend, the power preference, XR, the frame-rate cap and drawing while
// hidden are the viewer's to apply (it makes the canvas and runs the loop).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DContext, Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';

const C = Canvas3DParams as Record<string, PD.Any>;
const group = (p: PD.Any) => (p as PD.Group<PD.Params>).params as Record<string, PD.Any>;
const omit = (ps: Record<string, PD.Any>, keys: readonly string[]) =>
  Object.fromEntries(Object.entries(ps).filter(([k]) => !keys.includes(k)));
const pickOf = (ps: Record<string, PD.Any>, keys: readonly string[]) => Object.fromEntries(keys.map((k) => [k, ps[k]]));
/** A mapped engine param's `on` params. */
const onParams = (p: PD.Any) => ((p as PD.Mapped<any>).map('on') as PD.Group<PD.Params>).params;

/**
 * The camera's helper, its axes placed for a page with a row along the canvas's bottom: their origin 28 px in from both
 * edges, the middle of a row 40 high and 8 px in (viewer › Stage, The axes), and short enough to turn there whole.
 */
function helperParams(): PD.Group<PD.Params> {
  const helper = group(C.camera).helper as PD.Group<PD.Params>;
  const axes = helper.params.axes as PD.Mapped<PD.NamedParams>;
  const place = { scale: 0.25, locationOffsetX: -3.25, locationOffsetY: -3.25 };
  const on = PD.Group(PD.withDefaults(onParams(axes), place) as PD.Params);
  const placed: PD.Any = {
    ...axes,
    defaultValue: { name: 'on', params: on.defaultValue },
    map: (name: string) => (name === 'on' ? on : axes.map(name)),
  };
  const params: PD.Params = { ...helper.params, axes: placed };
  return { ...helper, params, defaultValue: PD.getDefaultValues(params) };
}

export const DeviceParams = {
  pixelScale: PD.Numeric(1, { min: 0.1, max: 2, step: 0.05 }),
  resolutionMode: PD.Select('auto', PD.arrayToOptions(['auto', 'scaled', 'native'] as const)),
  pickScale: PD.Numeric(0.25, { min: 0.1, max: 1, step: 0.05 }),
  backend: PD.Select('auto', PD.arrayToOptions(['auto', 'webgpu', 'webgl2', 'webgl1'] as const)),
  /** The range the canvas shows: standard, extended (HDR), or automatic by the screen (the context's). */
  displayRange: Canvas3DContext.Params.displayRange,
  powerPreference: PD.Select('default', PD.arrayToOptions(['default', 'high-performance', 'low-power'] as const)),
  /** The engine's multi-sampling (off, on when still, temporal), its level and extras: v5's group. */
  multiSample: C.multiSample as PD.Group<PD.Params>,
  /** The engine's sharpening of a scaled or antialiased frame, with its params (v5's Advanced). */
  sharpening: group(C.postprocessing).sharpening as PD.Mapped<PD.NamedParams>,
  /** How transparency is drawn: blended, weighted blended, depth peeling (v5's Advanced). */
  transparency: PD.Select('wboit', PD.arrayToOptions(['blended', 'wboit', 'dpoit'] as const)),
  /** Hierarchical Z-buffer occlusion culling, its group (v5's Advanced). */
  hiZ: C.hiZ as PD.Group<PD.Params>,
  /** Progressive illumination's iterations per still frame (2^x). */
  illuminationBudget: PD.Numeric(5, { min: 0, max: 16, step: 1 }),
  /** Progressive illumination's pace: renders per frame and the target frame rate (v5's illumination group). */
  illuminationPace: PD.Group({
    rendersPerFrame: group(C.illumination).rendersPerFrame,
    targetFps: group(C.illumination).targetFps,
  }),
  /** 0: none. */
  frameRateCap: PD.Numeric(0, { min: 0, max: 240, step: 1 }),
  renderWhileHidden: PD.Boolean(false),
  xr: PD.Select('auto', PD.arrayToOptions(['auto', 'always', 'never'] as const)),
  rotateSpeed: PD.Numeric(5, { min: 1, max: 10, step: 1 }),
  zoomSpeed: PD.Numeric(7, { min: 1, max: 15, step: 1 }),
  /** The trackball's spin or rock (v5's `animate`): the toolbar's Spin, `camera.spin`. */
  animate: group(C.trackball).animate as PD.Mapped<PD.NamedParams>,
  /** The camera's helper: the axes and the scale bar over the canvas (v5's camera group). */
  cameraHelper: helperParams(),
  /** Side-by-side stereo: the viewer's hardware (a headset, glasses), not the picture. */
  stereo: PD.Boolean(false),
  /** Camera moves are cuts (the person's setting; the platform's is the viewer's to pass). */
  reducedMotion: PD.Boolean(false),
  // v5's Viewport, the rest of its device items (plugin › Canvas › Look and device): each the engine's param, its default
  /** Postprocessing on, and its antialiasing (FXAA, SMAA, off). */
  postprocessing: PD.Group({
    enabled: group(C.postprocessing).enabled,
    antialiasing: group(C.postprocessing).antialiasing,
  }),
  /**
   * Checkers behind a transparent background: on (the engine's is off), so the person sees the transparency the look
   * asks for; drawn by the canvas only (its element's style), never into an image (plugin › Canvas › Look and device).
   */
  checkeredTransparentBackground: PD.Boolean(true, {
    description: 'While the background is transparent, show checkers behind the picture (an image stays transparent)',
  }),
  dpoitIterations: C.dpoitIterations,
  volumeResolutionScale: C.volumeResolutionScale,
  pickPadding: C.pickPadding,
  pickingAlphaThreshold: group(C.renderer).pickingAlphaThreshold,
  userInteractionReleaseMs: C.userInteractionReleaseMs,
  /** For development: frame times and the memory in use, drawn on the canvas (the engine's `stats`). */
  stats: C.stats,
  /**
   * The engine's own camera reset (`cameraResetDurationMs`, `…Easing`, `…Trajectory`: a reset Canvas3D asks for without
   * a duration); the plugin's moves ease by `config.camera.transition` (plugin › Canvas › Camera).
   */
  cameraReset: PD.Group({
    durationMs: C.cameraResetDurationMs,
    easing: C.cameraResetEasing,
    trajectory: C.cameraResetTrajectory,
  }),
  manualReset: group(C.camera).manualReset,
  /** The trackball's other params (pan and move speeds, fly mode, damping, distances). */
  trackball: PD.Group(omit(group(C.trackball), ['rotateSpeed', 'zoomSpeed', 'animate'])),
  /** Stereo's eyes (separation, focus), used while `stereo` is on. */
  stereoCamera: PD.Group(onParams(group(C.camera).stereo)),
  /** Hover and click handling: their rate, atoms over bonds, a pick by ray. */
  interaction: C.interaction as PD.Group<PD.Params>,
  /** The renderer's device items: time-based animations, draw lists, the sphere raster, levels frozen or tinted. */
  rendering: PD.Group(
    pickOf(group(C.renderer), [
      'enableAnimation',
      'drawLists',
      'sphereRaster',
      'sphereRasterRadius',
      'sphereRasterObjects',
      'levelSpread',
      'freezeLevels',
      'debugLevels',
    ]),
  ),
  /** Where in the canvas the scene is drawn. */
  viewport: C.viewport as PD.Mapped<PD.NamedParams>,
  /** The XR pointer. */
  pointer: C.pointer as PD.Group<PD.Params>,
  /** XR's scene: target distance, postprocessing, resolution, the scene's radius in meters. */
  xrView: C.xr as PD.Group<PD.Params>,
};

export type DeviceSettings = PD.Values<typeof DeviceParams>;
