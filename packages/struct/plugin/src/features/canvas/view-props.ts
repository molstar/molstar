/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The look and the device written to a view's Canvas3D (plugin › Canvas › Look and device): loaded when a view first
// draws (a plugin with no view never needs it), and by an open of a session whose look is engine props (v5).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  type Canvas3D,
  type Canvas3DContext,
  Canvas3DParams,
  type Canvas3DProps,
  getPostprocessingParams,
  type PartialCanvas3DProps,
} from '@molstar/graphics/canvas3d/canvas3d';
import type { ScreenEffect } from '@molstar/graphics/canvas3d/effects/effect';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { describeDisplayRange } from '@molstar/graphics/canvas3d/light-mode';
import { PassKinds, type PassRegistry } from '@molstar/graphics/canvas3d/passes/pass-set';
import { getUnsupportedReasons } from '@molstar/graphics/canvas3d/passes/supported-props';
import type { DeviceSettings } from './device.js';
import type { CanvasDrawn } from './model.js';
import type { PartLoading } from './part-loading.js';
import type { LazyCanvasPart } from './part.js';
import {
  type CanvasLook,
  type CanvasLookPatch,
  IlluminationLook,
  type LookEffect,
  lookOf,
  MarkingRendererRest,
  type Mapped,
  onDefaults,
  PP,
  pick,
  RendererLookRest,
  toColor,
} from './look.js';

const color = (c: unknown): number | undefined => (c === undefined ? undefined : toColor(c));

function mappedOf(e: LookEffect | undefined, now: Mapped, defaults: Readonly<Record<string, unknown>>) {
  if (!e) return undefined;
  const on = e.on ?? now.name === 'on';
  if (!on) return { name: 'off', params: {} };
  const base = now.name === 'on' ? now.params : defaults;
  return { name: 'on', params: { ...base, ...(e.params ?? {}) } };
}

/** `look` (sections) applied over `now` as Canvas3D props: only the sections and items it names. */
export function propsOfLook(look: CanvasLookPatch, now: Canvas3DProps): PartialCanvas3DProps {
  const out: Record<string, any> = {};
  const renderer: Record<string, unknown> = {};
  const pp: Record<string, unknown> = {};
  const { background: bg, lighting, marking, camera, clipping, fog, illumination } = look;
  if (bg) {
    if (bg.color !== undefined) renderer.backgroundColor = color(bg.color);
    if (bg.transparent !== undefined) out.transparentBackground = bg.transparent;
    if (bg.style) {
      const name = bg.style.name ?? now.postprocessing.background.variant.name;
      const same = name === now.postprocessing.background.variant.name;
      // another style starts from its own defaults (the engine's)
      const variant = (PP.background as PD.Group<any>).params.variant as PD.Mapped<any>;
      const base = same
        ? now.postprocessing.background.variant.params
        : PD.getDefaultValues((variant.map(name) as PD.Group<any>).params);
      const params = { ...base, ...(bg.style.params ?? {}) };
      pp.background = { ...now.postprocessing.background, variant: { name, params } };
    }
  }
  if (lighting) {
    if (lighting.light) renderer.light = lighting.light.map((l) => ({ ...l, color: color(l.color) }));
    if (lighting.ambient?.color !== undefined) renderer.ambientColor = color(lighting.ambient.color);
    if (lighting.ambient?.intensity !== undefined) renderer.ambientIntensity = lighting.ambient.intensity;
    if (lighting.exposure !== undefined) renderer.exposure = lighting.exposure;
    if (lighting.colorSpace !== undefined) renderer.colorSpace = lighting.colorSpace;
    if (lighting.params) Object.assign(renderer, pick(lighting.params, RendererLookRest));
    const light = renderer.environment as Partial<Mapped> | undefined;
    if (light) {
      const { environment: before } = now.renderer;
      const { name = before.name, params } = light;
      // (as a background's style)
      const kinds = (Canvas3DParams.renderer as PD.Group<any>).params.environment as PD.Mapped<any>;
      const base =
        name === before.name ? before.params : PD.getDefaultValues((kinds.map(name) as PD.Group<any>).params);
      renderer.environment = { name, params: { ...base, ...params } };
    }
  }
  const effects = [
    ['occlusion', 'occlusion'],
    ['shadow', 'shadow'],
    ['outline', 'outline'],
    ['depthOfField', 'dof'],
    ['bloom', 'bloom'],
    ['glowLight', 'glowLight'],
    ['toneMapping', 'toneMapping'],
  ] as const;
  for (const [section, key] of effects) {
    const m = mappedOf(look[section] as LookEffect, now.postprocessing[key] as Mapped, onDefaults(PP[key]));
    if (m) pp[key] = m;
  }
  // the order as a whole: an effect it does not name runs at its own order (a look saved before it: today's)
  if (look.effectOrder) pp.priority = { ...look.effectOrder };
  if (fog) {
    const on = fog.on ?? now.cameraFog.name === 'on';
    const intensity = fog.intensity ?? (now.cameraFog.name === 'on' ? now.cameraFog.params.intensity : 15);
    out.cameraFog = on ? { name: 'on', params: { intensity } } : { name: 'off', params: {} };
  }
  if (illumination) {
    const enabled = illumination.on ?? now.illumination.enabled;
    out.illumination = { ...pick(illumination.params ?? {}, IlluminationLook), enabled };
  }
  if (marking) {
    for (const k of ['highlightColor', 'selectColor', 'markPrimaryColor', 'markSecondaryColor'] as const)
      if (marking[k] !== undefined) renderer[k] = color(marking[k]);
    for (const k of ['highlightStrength', 'selectStrength'] as const)
      if (marking[k] !== undefined) renderer[k] = marking[k];
    if (marking.params) {
      Object.assign(renderer, pick(marking.params, MarkingRendererRest));
      if ('dimColor' in marking.params) renderer.dimColor = color(marking.params.dimColor);
      const m = pick(
        marking.params,
        Object.keys(PD.getDefaultValues((Canvas3DParams.marking as PD.Group<any>).params)),
      );
      if (Object.keys(m).length) out.marking = m;
    }
  }
  if (camera) {
    const c: Record<string, unknown> = { ...now.camera };
    if (camera.projection !== undefined) c.mode = camera.projection;
    if (camera.fov !== undefined) c.fov = camera.fov;
    out.camera = c;
  }
  if (clipping) {
    const c: Record<string, unknown> = {};
    for (const k of ['radius', 'near', 'far', 'minNear'] as const) if (clipping[k] !== undefined) c[k] = clipping[k];
    if (Object.keys(c).length) out.cameraClipping = { ...now.cameraClipping, ...c };
    if (clipping.radiusFactor !== undefined) out.sceneRadiusFactor = clipping.radiusFactor;
    const g = mappedOf(clipping.ghost as LookEffect, now.clipGhost as Mapped, onDefaults(Canvas3DParams.clipGhost));
    if (g) out.clipGhost = g;
  }
  if (Object.keys(renderer).length) out.renderer = renderer;
  if (Object.keys(pp).length) out.postprocessing = pp;
  return out as PartialCanvas3DProps;
}

/** Canvas3D props with a partial over them, a group by its items (as `Canvas3D.setProps`). */
export function applyProps(props: Canvas3DProps, partial: PartialCanvas3DProps): Canvas3DProps {
  const out: Record<string, any> = { ...props };
  for (const [k, v] of Object.entries(partial)) {
    if (v === undefined) continue;
    const now = out[k];
    const mapped = v && typeof v === 'object' && 'name' in v && 'params' in v;
    out[k] =
      !mapped && now && typeof now === 'object' && !Array.isArray(now) && typeof v === 'object' ? { ...now, ...v } : v;
  }
  return out as Canvas3DProps;
}

/** A look from Canvas3D props (a v5 session's): its look items, the device's dropped. */
export function lookOfProps(props: Partial<Canvas3DProps>): CanvasLook {
  return lookOf(applyProps(PD.getDefaultValues(Canvas3DParams), props as PartialCanvas3DProps));
}

/** `look` with an engine snapshot's canvas props over it, where no canvas takes them. */
export function lookWithProps(look: CanvasLook, props: Partial<Canvas3DProps>): CanvasLook {
  const defaults = PD.getDefaultValues(Canvas3DParams);
  return lookOf(applyProps(applyProps(defaults, propsOfLook(look, defaults)), props as PartialCanvas3DProps));
}

/**
 * What of the device's settings the engine takes, applied to a view's canvas and its context. `text` false (a headless
 * view in Node, `HostedCanvas.text`): the scale bar off, its label needing a 2D canvas there is none of.
 */
export function applyDevice(canvas3d: Canvas3D, context: Canvas3DContext | undefined, d: DeviceSettings, text = true) {
  context?.setProps({
    displayRange: d.displayRange,
    pixelScale: d.pixelScale,
    resolutionMode: d.resolutionMode,
    pickScale: d.pickScale,
    transparency: d.transparency,
  });
  const p = canvas3d.props;
  const stereoOn = {
    ...onDefaults((Canvas3DParams.camera as PD.Group<any>).params.stereo),
    ...(d.stereoCamera as object),
  };
  const stereo = d.stereo ? { name: 'on' as const, params: stereoOn as never } : { name: 'off' as const, params: {} };
  const reset = d.cameraReset as DeviceSettings['cameraReset'];
  canvas3d.setProps({
    camera: {
      ...p.camera,
      stereo,
      helper: {
        ...p.camera.helper,
        ...(d.cameraHelper as object),
        ...(text ? {} : { scale: { name: 'off' as const, params: {} } }),
      },
      manualReset: d.manualReset,
    },
    multiSample: { ...p.multiSample, ...(d.multiSample as object) },
    illumination: { ...p.illumination, maxIterations: d.illuminationBudget, ...(d.illuminationPace as object) },
    trackball: {
      ...p.trackball,
      ...(d.trackball as object),
      rotateSpeed: d.rotateSpeed,
      zoomSpeed: d.zoomSpeed,
      animate: d.animate as never,
    },
    hiZ: { ...p.hiZ, ...(d.hiZ as object) },
    postprocessing: { ...p.postprocessing, ...(d.postprocessing as object), sharpening: d.sharpening as never },
    renderer: { ...p.renderer, ...(d.rendering as object), pickingAlphaThreshold: d.pickingAlphaThreshold },
    checkeredTransparentBackground: d.checkeredTransparentBackground,
    dpoitIterations: d.dpoitIterations,
    volumeResolutionScale: d.volumeResolutionScale,
    pickPadding: d.pickPadding,
    userInteractionReleaseMs: d.userInteractionReleaseMs,
    stats: d.stats,
    cameraResetDurationMs: reset.durationMs,
    cameraResetEasing: reset.easing,
    cameraResetTrajectory: reset.trajectory,
    interaction: { ...p.interaction, ...(d.interaction as object) },
    viewport: d.viewport as never,
    pointer: { ...p.pointer, ...(d.pointer as object) },
    xr: { ...p.xr, ...(d.xrView as object) },
  });
}

export { placeHelper } from './helper-raise.js';

/**
 * What a view's canvas draws (plugin › Canvas › Look and device): its own effects and its context's passes (the
 * engine's lists stay empty for a canvas attached to it), what the device cannot draw of them, the order param of the
 * output chain's effects it lists, and the display range in effect for the one asked (`asked`, the device's). A lazy
 * part not loaded yet is listed as the part is where it joins the canvas's own list (`joins`: the engine's lists, which a
 * canvas given lists of its own does not draw).
 */
export function drawnOf(
  canvas3d: Canvas3D,
  context: Canvas3DContext | undefined,
  asked: DeviceSettings['displayRange'],
  joins?: { readonly effects: unknown; readonly passes: unknown; readonly parts: PartLoading },
): CanvasDrawn {
  const list = (canvas3d as Partial<Pick<Canvas3D, 'effects'>>).effects;
  const set = (context as { passes?: { set?: PassRegistry } } | undefined)?.passes?.set;
  const graphics = (canvas3d as Partial<Pick<Canvas3D, 'graphics'>>).graphics;
  const own = { effect: !!list && joins?.effects === list, pass: !!set && joins?.passes === set };
  const lazy = joins?.parts.parts.filter((p) => own[p.kind]) ?? [];
  const names = (ids: readonly string[]) => ids.filter((id) => lazy.some((p) => p.id === id));
  const loading = names(joins?.parts.loading ?? []);
  const failed = names(Object.keys(joins?.parts.failed ?? {}));
  const later = lazy.filter((p) => p.kind === 'effect' && !list!.has(p.id));
  // the order as with every lazy part loaded: by what orders each. Copies: a list counts its own effects as listed
  const chain = later.length
    ? new EffectList([...list!.screen.map((e) => ({ ...e })), ...later.flatMap((p) => (p.chain ? [placed(p)] : []))])
    : list;
  const order = chain?.screen.length ? getPostprocessingParams(chain).priority : undefined;
  return {
    effects: list ? [...list.ids, ...later.map((p) => p.id)] : [],
    passes: set ? PassKinds.filter((k) => set.has(k) || lazy.some((p) => p.id === k)) : [],
    // a canvas with no graphics context of its own (a test's stand-in) has nothing it cannot draw
    unsupported: graphics?.capabilities ? getUnsupportedReasons(graphics, list?.all ?? [], set) : {},
    ...(order ? { order } : {}),
    displayRange: describeDisplayRange(asked, context),
    ...(loading.length ? { loading } : {}),
    ...(failed.length ? { failed: Object.fromEntries(failed.map((id) => [id, joins!.parts.failed[id]])) } : {}),
  };
}

/** A lazy effect of the output chain as a list orders it: no code of its own. */
const placed = (p: LazyCanvasPart) => ({ id: p.id, ...p.chain }) as ScreenEffect;
