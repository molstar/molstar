/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The look and the device (plugin › Canvas › Look and device): every Canvas3D prop is one or the other, by the table
// below; the look is the document's (`scene.canvas[viewId]`, committed, undone, saved), by section, each item the
// engine's param of the same meaning; the device is a preference (`settings.set { area: 'device' }`), never saved.

import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Canvas3DParams, type Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';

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
    /**
     * Whether a person set the color (`models.canvas.backgroundSet`): the theme's background never shows over it. Absent
     * in a look saved before it: judged by the color when restored (the defaults' is unset). No Canvas3D prop.
     */
    readonly own?: boolean;
    /** off, horizontal gradient, radial gradient, image, skybox, panorama: `postprocessing.background.variant`. */
    readonly style: { readonly name: string; readonly params?: Readonly<Record<string, unknown>> };
  };
  readonly lighting: {
    readonly light: readonly LookLight[];
    readonly ambient: { readonly color: number; readonly intensity: number };
    readonly exposure: number;
    /**
     * The colour space lights and colours are mixed in (the renderer's `colorSpace`: display or linear); absent in a look
     * saved before it (the engine's default then).
     */
    readonly colorSpace?: Canvas3DProps['renderer']['colorSpace'];
    /** The renderer's other look params (what lights the scene from around it, x-ray edge falloff, cel steps). */
    readonly params?: Readonly<Record<string, unknown>>;
  };
  readonly occlusion: LookEffect;
  readonly shadow: LookEffect;
  readonly outline: LookEffect;
  readonly depthOfField: LookEffect;
  readonly bloom: LookEffect;
  /** The glow light (the light the emissive parts cast); absent in a look saved before it. */
  readonly glowLight?: LookEffect;
  /** The output step's tone mapping; absent in a look saved before it. */
  readonly toneMapping?: LookEffect;
  /**
   * The order of the output chain's effects where their groups and constraints leave it open (`postprocessing.priority`:
   * lower runs earlier), by effect id; an effect not in it runs at its own order. Absent in a look saved before it: read
   * with today's order (the defaults' empty map).
   */
  readonly effectOrder?: Readonly<Record<string, number>>;
  readonly fog: { readonly on: boolean; readonly intensity: number };
  /** Its look; its iteration budget is the device's. */
  readonly illumination: LookEffect;
  readonly marking: {
    readonly highlightColor: number;
    readonly selectColor: number;
    /**
     * A mark's two tones (plugin › Interaction › Channels: a PAE box's aligned and scored ranges), drawn in 3D, on the
     * PAE plot and in the band; absent in a look saved before them (`markTonesOf` reads the defaults then).
     */
    readonly markPrimaryColor?: number;
    readonly markSecondaryColor?: number;
    readonly highlightStrength: number;
    readonly selectStrength: number;
    /**
     * The selection's mark adapted to what it is drawn over (plugin › Selection › Marks: another color where the select
     * color's hue is lost on the selection's, an outline only on a selection the person colored); off (absent in a look
     * saved before it), the mark is the select, edge and highlight colors exactly as set. No Canvas3D prop: the look's
     * own item, read by the mark's reaction (a runtime adaptation is an option the person turns on).
     */
    readonly adaptive?: boolean;
    /** Dim color and strength, marker priority, color marker; the edges (`marking`). */
    readonly params?: Readonly<Record<string, unknown>>;
  };
  /** Stereo is the device's: it follows the viewer's hardware, not the picture. */
  readonly camera: { readonly projection: 'perspective' | 'orthographic'; readonly fov: number };
  readonly clipping: {
    readonly radius: number;
    /** Off: the near plane stays at the scene's radius (the engine's `cameraClipping.near`, `clipNear`). */
    readonly near: boolean;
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
  camera: { mode: L, fov: L, stereo: D, helper: D, manualReset: D },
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
    glowLight: L,
    toneMapping: L,
    // the output chain's order of effects: the look's `effectOrder`
    priority: L,
  },
  marking: L,
  clipGhost: L,
  illumination: {
    enabled: L,
    maxIterations: D,
    denoise: L,
    denoiseTolerance: L,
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
    frontThickness: L,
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
    markPrimaryColor: L,
    markSecondaryColor: L,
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
    environment: L,
    colorSpace: L,
    enableAnimation: D,
    drawLists: D,
    sphereRaster: D,
    sphereRasterRadius: D,
    sphereRasterObjects: D,
    levelSpread: D,
    freezeLevels: D,
    debugLevels: D,
  },
  trackball: D,
  interaction: D,
  pointer: D,
  xr: D,
  stats: D,
} as const satisfies { readonly [K in keyof Canvas3DProps]: PropSide | Readonly<Record<string, PropSide>> };

/** The look's effect sections by the effect's id (its key in the canvas's post-processing props). */
export const LookEffectIds = {
  occlusion: 'occlusion',
  shadow: 'shadow',
  outline: 'outline',
  depthOfField: 'dof',
  bloom: 'bloom',
  glowLight: 'glowLight',
  toneMapping: 'toneMapping',
} as const;
export type LookEffectSection = keyof typeof LookEffectIds;

/** The effects a reader may turn over the look's (`ShownLook`). */
export type ShownEffect = LookEffectSection | 'illumination';
export const ShownEffects: readonly ShownEffect[] = [
  'illumination',
  ...(Object.keys(LookEffectIds) as LookEffectSection[]),
];

/** What is drawn over the look (plugin › Canvas › The shown look); an item not in it is the look's. */
export interface ShownLook {
  readonly background?: number;
  readonly effects?: Readonly<Partial<Record<ShownEffect, boolean>>>;
}

/** The look as drawn with `shown` over it: a plain color for its background, an effect turned on with its own params. */
export function withShown(look: CanvasLook, { background, effects }: ShownLook): CanvasLook {
  const out: Record<string, unknown> = { ...look };
  if (background !== undefined)
    out.background = { ...look.background, color: background, transparent: false, style: { name: 'off', params: {} } };
  for (const [id, on] of Object.entries(effects ?? {})) {
    const now = look[id as ShownEffect];
    if (now?.on !== on) out[id] = { ...now, on };
  }
  return out as unknown as CanvasLook;
}

export type Mapped = { readonly name: string; readonly params: Readonly<Record<string, unknown>> };

/** The 'on' params' defaults of a mapped engine param (what an effect turned on without params gets). */
export function onDefaults(param: PD.Any): Readonly<Record<string, unknown>> {
  const map = (param as PD.Mapped<any>).map;
  return map ? (PD.getDefaultValues((map('on') as PD.Group<any>).params) as Record<string, unknown>) : {};
}

export const PP = (Canvas3DParams.postprocessing as PD.Group<any>).params as Record<string, PD.Any>;

function effectOf(v: Mapped, defaults: Readonly<Record<string, unknown>>): LookEffect {
  return v.name === 'on' ? { on: true, params: v.params } : { on: false, params: defaults };
}

export function pick<T extends object>(o: T, keys: readonly string[]): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  for (const k of keys) if (k in o) out[k] = (o as Record<string, unknown>)[k];
  return out;
}

export const RendererLookRest = ['environment', 'xrayEdgeFalloff', 'celSteps'] as const;
export const MarkingRendererRest = ['dimColor', 'dimStrength', 'markerPriority', 'colorMarker'] as const;
/** Illumination's look items (the table's `look` ones: a test keeps them equal); the rest is the device's budget. */
export const IlluminationLook = [
  'enabled',
  'denoise',
  'denoiseTolerance',
  'ignoreOutline',
  'steps',
  'refineSteps',
  'rayDistance',
  'thicknessMode',
  'minThickness',
  'thicknessFactor',
  'thickness',
  'frontThickness',
  'bounces',
  'shadowEnable',
  'shadowSoftness',
  'shadowThickness',
] as const;

/** The look of Canvas3D props. */
export function lookOf(p: Canvas3DProps): CanvasLook {
  const r = p.renderer;
  const illum = pick(p.illumination, IlluminationLook);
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
      colorSpace: r.colorSpace,
      // (an object of its own, as the background's style: whose its image is goes by it)
      params: { ...pick(r, RendererLookRest), environment: { ...r.environment } },
    },
    occlusion: effectOf(p.postprocessing.occlusion as Mapped, onDefaults(PP.occlusion)),
    shadow: effectOf(p.postprocessing.shadow as Mapped, onDefaults(PP.shadow)),
    outline: effectOf(p.postprocessing.outline as Mapped, onDefaults(PP.outline)),
    depthOfField: effectOf(p.postprocessing.dof as Mapped, onDefaults(PP.dof)),
    bloom: effectOf(p.postprocessing.bloom as Mapped, onDefaults(PP.bloom)),
    glowLight: effectOf(p.postprocessing.glowLight as Mapped, onDefaults(PP.glowLight)),
    toneMapping: effectOf(p.postprocessing.toneMapping as Mapped, onDefaults(PP.toneMapping)),
    effectOrder: { ...(p.postprocessing.priority ?? {}) },
    fog: {
      on: p.cameraFog.name === 'on',
      intensity: p.cameraFog.name === 'on' ? p.cameraFog.params.intensity : 15,
    },
    illumination: { on: p.illumination.enabled, params: illumParams },
    marking: {
      highlightColor: r.highlightColor,
      selectColor: r.selectColor,
      markPrimaryColor: r.markPrimaryColor,
      markSecondaryColor: r.markSecondaryColor,
      highlightStrength: r.highlightStrength,
      selectStrength: r.selectStrength,
      adaptive: false,
      params: { ...pick(r, MarkingRendererRest), ...p.marking },
    },
    camera: { projection: p.camera.mode, fov: p.camera.fov },
    clipping: {
      radius: p.cameraClipping.radius,
      near: p.cameraClipping.near,
      far: p.cameraClipping.far,
      minNear: p.cameraClipping.minNear,
      radiusFactor: p.sceneRadiusFactor,
      ghost: effectOf(p.clipGhost as Mapped, onDefaults(Canvas3DParams.clipGhost)),
    },
  };
}

/** A mark's two tones (plugin › Interaction › Channels). */
export interface MarkTones {
  readonly primary: number;
  readonly secondary: number;
}

/** A look's mark tones, the engine's defaults where a look saved before them has none. */
export function markTonesOf(look: CanvasLook): MarkTones {
  const r = Canvas3DParams.renderer.params;
  return {
    primary: look.marking.markPrimaryColor ?? r.markPrimaryColor.defaultValue,
    secondary: look.marking.markSecondaryColor ?? r.markSecondaryColor.defaultValue,
  };
}

/** The look of the engine's defaults. */
export function engineLook(): CanvasLook {
  return lookOf(PD.getDefaultValues(Canvas3DParams));
}

const isPlain = (v: unknown): v is Record<string, unknown> => !!v && typeof v === 'object' && !Array.isArray(v);

/** A color item (`color`, `…Color`) as a number. */
export const toColor = (c: unknown) => (typeof c === 'string' ? Color.fromHexStyle(c) : c) as number;

function merge(now: unknown, patch: unknown, key = ''): unknown {
  if (patch === undefined) return now;
  if (key === 'color' || key.endsWith('Color')) return toColor(patch);
  if (Array.isArray(patch)) return patch.map((v) => merge(undefined, v));
  // (a file somebody picked is one value: no copy of its items has its content)
  if (!isPlain(patch) || patch.kind === 'file') return patch;
  const out: Record<string, unknown> = isPlain(now) ? { ...now } : {};
  for (const [k, v] of Object.entries(patch)) out[k] = merge(out[k], v, k);
  return out;
}

/**
 * `look` with `patch` over it, by section and item (colors as numbers, lists whole, the effects' order whole); a
 * background style or an environment of another name starts from its own params.
 */
export function patchLook(look: CanvasLook, patch: CanvasLookPatch): CanvasLook {
  const out = merge(look, patch) as {
    background: { style: { name: string; params?: object } };
    lighting: { params: { environment?: Mapped } };
  };
  // the effects' order is replaced whole (an id it no longer names runs at its own order)
  if (patch.effectOrder !== undefined) (out as { effectOrder?: object }).effectOrder = { ...patch.effectOrder };
  const style = patch.background?.style;
  if (style?.name && style.name !== look.background.style.name)
    out.background.style = { name: style.name, params: { ...(style.params ?? {}) } };
  const light = patch.lighting?.params?.environment as Partial<Mapped> | undefined;
  if (light?.name && light.name !== (look.lighting.params?.environment as Mapped | undefined)?.name)
    out.lighting.params.environment = { name: light.name, params: { ...(light.params ?? {}) } };
  return out as unknown as CanvasLook;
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
