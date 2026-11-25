/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The look and the device (plugin › Canvas › Look and device): every Canvas3D prop is one or the other, by the table
// below; the look is the document's (`scene.canvas[viewId]`, committed, undone, saved), by section, each item the
// engine's param of the same meaning; the device is a preference (`settings.set { area: 'device' }`), never saved.

import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams, type Canvas3DProps, type PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';

/** A color: a number (`0xrrggbb`) or `#rrggbb`. */
export type ColorValue = number | string;

/** An effect: on or off, and its params (the engine's, kept while off). */
export interface LookEffect {
  readonly on: boolean;
  readonly params?: Readonly<Record<string, unknown>>;
}

export interface LookLight {
  readonly inclination: number;
  readonly azimuth: number;
  readonly color: number;
  readonly intensity: number;
}

/** The look of a view, by section (the engine's params; `fov` in degrees). */
export interface CanvasLook {
  readonly background: {
    readonly color: number;
    readonly transparent: boolean;
    /** off, horizontal gradient, radial gradient, image, skybox: `postprocessing.background.variant`. */
    readonly style: { readonly name: string; readonly params?: Readonly<Record<string, unknown>> };
  };
  readonly lighting: {
    readonly light: readonly LookLight[];
    readonly ambient: { readonly color: number; readonly intensity: number };
    readonly exposure: number;
    /** The renderer's other look params (x-ray edge falloff, cel steps). */
    readonly params?: Readonly<Record<string, unknown>>;
  };
  readonly occlusion: LookEffect;
  readonly shadow: LookEffect;
  readonly outline: LookEffect;
  readonly depthOfField: LookEffect;
  readonly bloom: LookEffect;
  readonly fog: { readonly on: boolean; readonly intensity: number };
  /** Its look; its iteration budget is the device's. */
  readonly illumination: LookEffect;
  readonly marking: {
    readonly highlightColor: number;
    readonly selectColor: number;
    readonly highlightStrength: number;
    readonly selectStrength: number;
    /** Dim color and strength, marker priority, color marker; the edges (`marking`). */
    readonly params?: Readonly<Record<string, unknown>>;
  };
  readonly camera: {
    readonly projection: 'perspective' | 'orthographic';
    readonly fov: number;
    readonly stereo: boolean;
  };
  readonly clipping: {
    readonly radius: number;
    readonly far: boolean;
    readonly minNear: number;
    readonly radiusFactor: number;
    /** What clip objects remove, drawn as a ghost (`clipGhost`). */
    readonly ghost: LookEffect;
  };
}

type PatchOf<T> = T extends readonly unknown[]
  ? T
  : T extends object
    ? { readonly [K in keyof T]?: K extends 'color' | `${string}Color` ? ColorValue : PatchOf<T[K]> }
    : T;

/** A patch of the look, by section and item; colors as numbers or `#rrggbb`. */
export type CanvasLookPatch = PatchOf<CanvasLook>;

/** Which side a Canvas3D prop is on. */
export type PropSide = 'look' | 'device';

const L = 'look' as const;
const D = 'device' as const;

/**
 * Every Canvas3D prop, classified (a group by its items where it holds both): the rule is whether it changes the picture
 * another person sees. A new engine prop fails the table test until it is classified here.
 */
export const CanvasPropSides = {
  camera: { mode: L, fov: L, stereo: L, helper: D, manualReset: D },
  cameraFog: L,
  cameraClipping: L,
  viewport: D,
  cameraResetDurationMs: D,
  cameraResetEasing: D,
  cameraResetTrajectory: D,
  sceneRadiusFactor: L,
  transparentBackground: L,
  checkeredTransparentBackground: D,
  dpoitIterations: D,
  volumeResolutionScale: D,
  pickPadding: D,
  userInteractionReleaseMs: D,
  multiSample: D,
  postprocessing: {
    enabled: D,
    occlusion: L,
    shadow: L,
    outline: L,
    dof: L,
    antialiasing: D,
    sharpening: D,
    background: L,
    bloom: L,
  },
  marking: L,
  clipGhost: L,
  illumination: {
    enabled: L,
    maxIterations: D,
    denoise: L,
    denoiseThreshold: L,
    ignoreOutline: L,
    rendersPerFrame: D,
    targetFps: D,
    steps: L,
    refineSteps: L,
    rayDistance: L,
    thicknessMode: L,
    minThickness: L,
    thicknessFactor: L,
    thickness: L,
    bounces: L,
    shadowEnable: L,
    shadowSoftness: L,
    shadowThickness: L,
  },
  hiZ: D,
  renderer: {
    backgroundColor: L,
    pickingAlphaThreshold: D,
    colorMarker: L,
    highlightColor: L,
    selectColor: L,
    dimColor: L,
    highlightStrength: L,
    selectStrength: L,
    dimStrength: L,
    markerPriority: L,
    xrayEdgeFalloff: L,
    celSteps: L,
    exposure: L,
    light: L,
    ambientColor: L,
    ambientIntensity: L,
    enableAnimation: D,
    drawLists: D,
    sphereRaster: D,
    sphereRasterRadius: D,
    sphereRasterObjects: D,
  },
  trackball: D,
  interaction: D,
  pointer: D,
  xr: D,
} as const satisfies { readonly [K in keyof Canvas3DProps]: PropSide | Readonly<Record<string, PropSide>> };

type Mapped = { readonly name: string; readonly params: Readonly<Record<string, unknown>> };

/** The 'on' params' defaults of a mapped engine param (what an effect turned on without params gets). */
function onDefaults(param: PD.Any): Readonly<Record<string, unknown>> {
  const map = (param as PD.Mapped<any>).map;
  return map ? (PD.getDefaultValues((map('on') as PD.Group<any>).params) as Record<string, unknown>) : {};
}

const PP = (Canvas3DParams.postprocessing as PD.Group<any>).params as Record<string, PD.Any>;

function effectOf(v: Mapped, defaults: Readonly<Record<string, unknown>>): LookEffect {
  return v.name === 'on' ? { on: true, params: v.params } : { on: false, params: defaults };
}

function mappedOf(e: LookEffect | undefined, now: Mapped, defaults: Readonly<Record<string, unknown>>) {
  if (!e) return undefined;
  const on = e.on ?? now.name === 'on';
  if (!on) return { name: 'off', params: {} };
  const base = now.name === 'on' ? now.params : defaults;
  return { name: 'on', params: { ...base, ...(e.params ?? {}) } };
}

function pick<T extends object>(o: T, keys: readonly string[]): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  for (const k of keys) if (k in o) out[k] = (o as Record<string, unknown>)[k];
  return out;
}

const RendererLookRest = ['xrayEdgeFalloff', 'celSteps'] as const;
const MarkingRendererRest = ['dimColor', 'dimStrength', 'markerPriority', 'colorMarker'] as const;
const lookKeys = (side: Readonly<Record<string, PropSide>>) => Object.keys(side).filter((k) => side[k] === L);

/** The look of Canvas3D props. */
export function lookOf(p: Canvas3DProps): CanvasLook {
  const r = p.renderer;
  const illum = pick(p.illumination, lookKeys(CanvasPropSides.illumination));
  const { enabled: _enabled, ...illumParams } = illum;
  return {
    background: {
      color: r.backgroundColor,
      transparent: p.transparentBackground,
      style: {
        name: p.postprocessing.background.variant.name,
        params: p.postprocessing.background.variant.params as Record<string, unknown>,
      },
    },
    lighting: {
      light: r.light.map((l) => ({ ...l })),
      ambient: { color: r.ambientColor, intensity: r.ambientIntensity },
      exposure: r.exposure,
      params: pick(r, RendererLookRest),
    },
    occlusion: effectOf(p.postprocessing.occlusion as Mapped, onDefaults(PP.occlusion)),
    shadow: effectOf(p.postprocessing.shadow as Mapped, onDefaults(PP.shadow)),
    outline: effectOf(p.postprocessing.outline as Mapped, onDefaults(PP.outline)),
    depthOfField: effectOf(p.postprocessing.dof as Mapped, onDefaults(PP.dof)),
    bloom: effectOf(p.postprocessing.bloom as Mapped, onDefaults(PP.bloom)),
    fog: {
      on: p.cameraFog.name === 'on',
      intensity: p.cameraFog.name === 'on' ? p.cameraFog.params.intensity : 15,
    },
    illumination: { on: p.illumination.enabled, params: illumParams },
    marking: {
      highlightColor: r.highlightColor,
      selectColor: r.selectColor,
      highlightStrength: r.highlightStrength,
      selectStrength: r.selectStrength,
      params: { ...pick(r, MarkingRendererRest), ...p.marking },
    },
    camera: { projection: p.camera.mode, fov: p.camera.fov, stereo: p.camera.stereo.name === 'on' },
    clipping: {
      radius: p.cameraClipping.radius,
      far: p.cameraClipping.far,
      minNear: p.cameraClipping.minNear,
      radiusFactor: p.sceneRadiusFactor,
      ghost: effectOf(p.clipGhost as Mapped, onDefaults(Canvas3DParams.clipGhost)),
    },
  };
}

const color = (c: unknown): number | undefined =>
  c === undefined ? undefined : typeof c === 'string' ? Color.fromHexStyle(c) : (c as number);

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
      const params = { ...(same ? now.postprocessing.background.variant.params : {}), ...(bg.style.params ?? {}) };
      pp.background = { ...now.postprocessing.background, variant: { name, params } };
    }
  }
  if (lighting) {
    if (lighting.light) renderer.light = lighting.light.map((l) => ({ ...l, color: color(l.color) }));
    if (lighting.ambient?.color !== undefined) renderer.ambientColor = color(lighting.ambient.color);
    if (lighting.ambient?.intensity !== undefined) renderer.ambientIntensity = lighting.ambient.intensity;
    if (lighting.exposure !== undefined) renderer.exposure = lighting.exposure;
    if (lighting.params) Object.assign(renderer, pick(lighting.params, RendererLookRest));
  }
  const effects = [
    ['occlusion', 'occlusion'],
    ['shadow', 'shadow'],
    ['outline', 'outline'],
    ['depthOfField', 'dof'],
    ['bloom', 'bloom'],
  ] as const;
  for (const [section, key] of effects) {
    const m = mappedOf(look[section] as LookEffect, now.postprocessing[key] as Mapped, onDefaults(PP[key]));
    if (m) pp[key] = m;
  }
  if (fog) {
    const on = fog.on ?? now.cameraFog.name === 'on';
    const intensity = fog.intensity ?? (now.cameraFog.name === 'on' ? now.cameraFog.params.intensity : 15);
    out.cameraFog = on ? { name: 'on', params: { intensity } } : { name: 'off', params: {} };
  }
  if (illumination) {
    const enabled = illumination.on ?? now.illumination.enabled;
    out.illumination = { ...pick(illumination.params ?? {}, lookKeys(CanvasPropSides.illumination)), enabled };
  }
  if (marking) {
    for (const k of ['highlightColor', 'selectColor'] as const)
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
    if (camera.stereo !== undefined)
      c.stereo =
        camera.stereo === (now.camera.stereo.name === 'on')
          ? now.camera.stereo
          : camera.stereo
            ? { name: 'on', params: onDefaults((Canvas3DParams.camera as PD.Group<any>).params.stereo) }
            : { name: 'off', params: {} };
    out.camera = c;
  }
  if (clipping) {
    const c: Record<string, unknown> = {};
    for (const k of ['radius', 'far', 'minNear'] as const) if (clipping[k] !== undefined) c[k] = clipping[k];
    if (Object.keys(c).length) out.cameraClipping = { ...now.cameraClipping, ...c };
    if (clipping.radiusFactor !== undefined) out.sceneRadiusFactor = clipping.radiusFactor;
    const g = mappedOf(clipping.ghost as LookEffect, now.clipGhost as Mapped, onDefaults(Canvas3DParams.clipGhost));
    if (g) out.clipGhost = g;
  }
  if (Object.keys(renderer).length) out.renderer = renderer;
  if (Object.keys(pp).length) out.postprocessing = pp;
  return out as PartialCanvas3DProps;
}

/** The look of the engine's defaults. */
export function engineLook(): CanvasLook {
  return lookOf(PD.getDefaultValues(Canvas3DParams));
}

/** `look` with `patch` over it, read back through the engine's props (so a patch's colors and defaults normalize). */
export function patchLook(look: CanvasLook, patch: CanvasLookPatch): CanvasLook {
  const defaults = PD.getDefaultValues(Canvas3DParams);
  const base = applyProps(defaults, propsOfLook(look as CanvasLookPatch, defaults));
  return lookOf(applyProps(base, propsOfLook(patch, base)));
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

/** Structural equality of looks (what "already so" means). */
export function sameLook(a: unknown, b: unknown): boolean {
  if (Object.is(a, b)) return true;
  if (typeof a !== 'object' || typeof b !== 'object' || a === null || b === null) return false;
  if (Array.isArray(a) !== Array.isArray(b)) return false;
  const ka = Object.keys(a);
  if (ka.length !== Object.keys(b).length) return false;
  for (const k of ka) if (!sameLook((a as Record<string, unknown>)[k], (b as Record<string, unknown>)[k])) return false;
  return true;
}
