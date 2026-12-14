/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author Herman Bergwerf <post@hbergwerf.nl>
 * @author Adam Midlik <midlik@gmail.com>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { BehaviorSubject, type Observable, Subject, debounceTime, merge } from 'rxjs';
import type { PickingId } from '@molstar/graphics/geo/geometry/picking';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { type Frame, createFrame } from '@molstar/graphics/gl/renderable';
import { type ColorSpace, RendererParams, type RendererStats } from '@molstar/graphics/gl/renderer';
import { getHdrColorType } from './passes/hdr.js';
import { MaxLightCount } from '@molstar/graphics/gl/renderable/schema';
import { Scene } from '@molstar/graphics/gl/scene';
import { type PrecompileList, PrecompileRecorder } from '@molstar/graphics/gl/precompile';
import {
  createGraphicsContext,
  type GraphicsBackendDescriptor,
  type GraphicsContextAttribs,
} from '@molstar/graphics/gl/backend';
import type { DisplayRange, GraphicsContext, GraphicsDestroyOptions } from '@molstar/graphics/gl/context';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { type EasingFunction, EasingParamDefinition } from '@molstar/core/math/easing';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { Ray3D } from '@molstar/core/math/geometry/primitives/ray3d';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { degToRad, radToDeg } from '@molstar/core/math/misc';
import { Loci } from '@molstar/model/model/loci';
import { Representation } from '@molstar/graphics/repr/representation';
import { shallowEqual } from '@molstar/core/util';
import type { AssetManager } from '@molstar/core/util/assets';
import { isMobileBrowser } from '@molstar/core/util/browser';
import { addConsoleStatsProvider, isDebugMode, removeConsoleStatsProvider } from '@molstar/core/util/debug';
import { InputObserver } from '@molstar/core/util/input/input-observer';
import type { MarkerAction } from '@molstar/core/util/marker-action';
import { now } from '@molstar/core/util/now';
import { deepClone } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { produce } from '@molstar/core/util/produce';
import { Camera } from './camera.js';
import { StereoCamera, StereoCameraParams } from './camera/stereo.js';
import type { CameraTransitionManager } from './camera/transition.js';
import { TransitionTrajectoryParamDefinition, type TransitionTrajectory } from './camera/transition-functions.js';
import { Viewport } from './camera/util.js';
import { DefaultTrackballControlsAttribs, TrackballControls, TrackballControlsParams } from './controls/trackball.js';
import { CameraHelperParams, isCameraAxesLoci } from './helper/camera-helper.js';
import type { DebugRegistry } from './helper/debug-registry.js';

import { Helper } from './helper/helper.js';
import {
  type Canvas3dClickEvent,
  type Canvas3dDragEvent,
  type Canvas3dHoverEvent,
  Canvas3dInteractionHelper,
  Canvas3dInteractionHelperParams,
} from './helper/interaction-events.js';
import { PointerHelperParams } from './helper/pointer-helper.js';
import { StatsDisplayParams } from './helper/stats-display.js';
import { DefaultXRManagerAttribs, XRManager, XRManagerParams } from './helper/xr-manager.js';
import { HiZParams } from './passes/hi-z.js';
import { ClipGhostOptionParams, IlluminationParams, MultiSampleParams } from './passes/params.js';
import { migrateCanvas3DProps } from './props-migration.js';

export { migrateCanvas3DProps } from './props-migration.js';
import { ImagePass, type ImageProps } from './passes/image.js';
import { isMaterialColorMarker, MarkingParams } from './passes/marking.js';
import type { TransparencyMode } from './passes/draw.js';
import { createSupportedPropsLimiter } from './passes/supported-props.js';
import { type CanvasEffect, EffectList } from './effects/effect-list.js';
import {
  createEffectPointer,
  readsPointer,
  releasePointer,
  type ScreenEffect,
  updatePointer,
} from './effects/effect.js';
import { camelCaseToWords } from '@molstar/core/util/string';
import type { MultiSampleHelper, MultiSamplePass } from './passes/multi-sample.js';
import { Passes } from './passes/passes.js';
import { PassRegistry, type PassSet } from './passes/pass-set.js';
import { FrameProductTable, type FrameProducts } from './passes/products.js';
import { createCanvas3DCameraReset } from './camera-reset.js';
import { createCanvas3DContextParts, disposeCanvas3DContextParts } from './context-parts.js';
import { createCanvas3DFrameRender } from './frame-render.js';
import type { PickQueryHit } from './helper/pick-helper.js';
import { getJitterOffsets } from './passes/jitter.js';
import { OverlayPass } from './passes/overlay.js';
import type { Canvas3DLayers } from './layers.js';
import { type Canvas3DFrame, createCanvas3DFrameEvents } from './frame-events.js';
import type { Canvas3DParts } from './parts.js';
import { createCanvas3DPreparer } from './prepare.js';
import { logCanvas3DStats } from './console-stats.js';
import { createCanvas3DRepresentations } from './representations.js';
import { createCanvas3DMarks } from './marks.js';
import { type AsyncPickData, DefaultPickOptions, type PickResult } from './passes/pick.js';
import { PostprocessingParams } from './passes/postprocessing.js';
import type { ViewPlan } from './passes/draw.js';

export const CameraFogParams = {
  intensity: PD.Numeric(15, { min: 1, max: 100, step: 1 }),
};
/**
 * The range the canvas context is asked to show (`Canvas3DContext.Props.displayRange`: the display
 * transform): `standard`; `auto`, extended where the screen shows HDR now (`isHdrScreen`) and the browser confirms it,
 * standard otherwise, following the screen; `extended` forced (testing: on a standard screen it shows standard, the
 * curve skipped)
 */
export type DisplayRangeSetting = 'standard' | 'auto' | 'extended';

/** The display range's choices, for its params */
const DisplayRangeOptions: [DisplayRangeSetting, string][] = [
  ['standard', 'Standard'],
  ['auto', 'Automatic (HDR screens)'],
  ['extended', 'Extended (forced)'],
];

/** Whether the screen the page is on shows HDR now (`(dynamic-range: high)`): false without a page */
export function isHdrScreen() {
  return typeof matchMedia !== 'undefined' && matchMedia('(dynamic-range: high)').matches;
}

export const Canvas3DParams = {
  camera: PD.Group(
    {
      mode: PD.Select('perspective', PD.arrayToOptions(['perspective', 'orthographic'] as const), { label: 'Camera' }),
      helper: PD.Group(CameraHelperParams, { isFlat: true }),
      stereo: PD.MappedStatic(
        'off',
        {
          on: PD.Group(StereoCameraParams),
          off: PD.Group({}),
        },
        { cycle: true, hideIf: (p) => p?.mode !== 'perspective' },
      ),
      fov: PD.Numeric(45, { min: 10, max: 130, step: 1 }, { label: 'Field of View' }),
      manualReset: PD.Boolean(false, { isHidden: true }),
    },
    { pivot: 'mode' },
  ),
  cameraFog: PD.MappedStatic(
    'on',
    {
      on: PD.Group(CameraFogParams),
      off: PD.Group({}),
    },
    { cycle: true, description: 'Show fog in the distance' },
  ),
  cameraClipping: PD.Group(
    {
      radius: PD.Numeric(
        100,
        { min: 0, max: 99, step: 1 },
        { label: 'Clipping', description: 'How much of the scene to show.' },
      ),
      near: PD.Boolean(true, { description: 'Hide scene close to the camera' }),
      far: PD.Boolean(true, { description: 'Hide scene in the distance' }),
      minNear: PD.Numeric(
        1,
        { min: 0.1, max: 100, step: 0.1 },
        {
          description:
            'Minimal allowed distance of near clipping plane from the camera. Note, may cause performance issues rendering impostors when set too small and cause issues with outline rendering when too close to 0.',
        },
      ),
    },
    { pivot: 'radius' },
  ),
  viewport: PD.MappedStatic('canvas', {
    canvas: PD.Group({}),
    'static-frame': PD.Group({
      x: PD.Numeric(0),
      y: PD.Numeric(0),
      width: PD.Numeric(128),
      height: PD.Numeric(128),
    }),
    'relative-frame': PD.Group({
      x: PD.Numeric(0.33, { min: 0, max: 1, step: 0.01 }),
      y: PD.Numeric(0.33, { min: 0, max: 1, step: 0.01 }),
      width: PD.Numeric(0.5, { min: 0.01, max: 1, step: 0.01 }),
      height: PD.Numeric(0.5, { min: 0.01, max: 1, step: 0.01 }),
    }),
  }),

  cameraResetDurationMs: PD.Numeric(
    250,
    { min: 0, max: 1000, step: 1 },
    { description: 'The time it takes to reset the camera.' },
  ),
  cameraResetEasing: EasingParamDefinition('linear'),
  cameraResetTrajectory: TransitionTrajectoryParamDefinition('linear'),
  sceneRadiusFactor: PD.Numeric(1, { min: 1, max: 10, step: 0.1 }),
  transparentBackground: PD.Boolean(false),
  checkeredTransparentBackground: PD.Boolean(false),
  dpoitIterations: PD.Numeric(2, { min: 1, max: 10, step: 1 }),
  volumeResolutionScale: PD.Numeric(
    0.5,
    { min: 0.25, max: 1, step: 0.05 },
    {
      description:
        'Resolution of direct volumes relative to the drawing buffer, rounded down to a power of two (0.5, 0.25), ' +
        'upsampled with the depth (volumes are smooth, their cost is per pixel)',
    },
  ),
  pickPadding: PD.Numeric(
    3,
    { min: 0, max: 10, step: 1 },
    { description: 'Extra pixels to around target to check in case target is empty.' },
  ),
  userInteractionReleaseMs: PD.Numeric(
    250,
    { min: 0, max: 1000, step: 1 },
    { description: 'The time before the user is not considered interacting anymore.' },
  ),

  multiSample: PD.Group(MultiSampleParams),
  postprocessing: PD.Group(PostprocessingParams),
  marking: PD.Group(MarkingParams),
  clipGhost: ClipGhostOptionParams,
  illumination: PD.Group(IlluminationParams, { switchedBy: 'enabled' }),
  hiZ: PD.Group(HiZParams),
  renderer: PD.Group(RendererParams),
  trackball: PD.Group(TrackballControlsParams),
  interaction: PD.Group(Canvas3dInteractionHelperParams),

  pointer: PD.Group(PointerHelperParams),
  stats: PD.MappedStatic(
    'off',
    {
      on: PD.Group(StatsDisplayParams),
      off: PD.Group({}),
    },
    {
      cycle: true,
      description: 'For development: show frame times and the memory in use on screen (`StatsDisplay`)',
    },
  ),
  xr: PD.Group(XRManagerParams, { label: 'XR' }),
};
export const DefaultCanvas3DParams = PD.getDefaultValues(Canvas3DParams);
export type Canvas3DProps = PD.Values<typeof Canvas3DParams>;
export type PartialCanvas3DProps = {
  [K in keyof Canvas3DProps]?: Canvas3DProps[K] extends { name: string; params: any }
    ? Canvas3DProps[K]
    : Partial<Canvas3DProps[K]>;
};

/**
 * The post-processing params of the effects of `effects` (a canvas's, `Canvas3D.effects`), keyed by id: the passes' own
 * (`enabled`, `background`) and the built-in effects listed in the order of `PostprocessingParams`, the others after
 */
export function getPostprocessingParams(effects: EffectList): PD.Params {
  const params: PD.Params = {};
  for (const [id, param] of Object.entries(PostprocessingParams)) {
    if (id === 'enabled' || id === 'background') params[id] = param;
    else {
      const effect = effects.get(id);
      if (effect) params[id] = effect.param as PD.Any;
    }
  }
  for (const effect of effects.all) if (!(effect.id in params)) params[effect.id] = effect.param as PD.Any;
  // the static (hidden) one where no effect of the chain is listed
  params.priority = getPriorityParam(effects) ?? PostprocessingParams.priority;
  return params;
}

/**
 * The user's priority of each listed effect of the output chain (`PostprocessingProps.priority`), its own `order` by
 * default: a field per effect, described by what else decides its place (its group, the effects it runs after or
 * before by their classes), which a priority cannot change. Hidden where no effect is listed
 */
function getPriorityParam(effects: EffectList): PD.Any | undefined {
  const screen = effects.screen;
  if (screen.length === 0) return undefined;
  const label = (e: ScreenEffect) => e.param.label ?? camelCaseToWords(e.id);
  const fields: PD.Params = {};
  for (const effect of screen) {
    const after: string[] = [];
    const before: string[] = [];
    for (const other of screen) {
      if (other === effect || other.stage !== effect.stage) continue;
      const otherFirst =
        (effect.after && other.classes?.some((c) => effect.after!.includes(c))) ||
        (other.before && effect.classes?.some((c) => other.before!.includes(c)));
      const effectFirst =
        (other.after && effect.classes?.some((c) => other.after!.includes(c))) ||
        (effect.before && other.classes?.some((c) => effect.before!.includes(c)));
      if (otherFirst) after.push(label(other));
      if (effectFirst) before.push(label(other));
    }
    const decided = [
      `Group: ${effect.stage}`,
      after.length ? `after ${after.join(', ')}` : '',
      before.length ? `before ${before.join(', ')}` : '',
    ].filter((s) => s);
    fields[effect.id] = PD.Numeric(
      effect.order,
      { min: -100, max: 100, step: 1 },
      {
        label: label(effect),
        description: `Lower runs earlier, where its group and constraints leave the order open (${decided.join('; ')})`,
      },
    );
  }
  return PD.Group(fields, {
    label: 'Effect Order',
    description: 'The order of the effects where their groups and constraints leave it open: lower runs earlier',
    hideIf: (p: { enabled?: boolean }) => p.enabled === false,
  }) as PD.Any;
}

/**
 * The canvas params with the post-processing of the effects of `effects` (`getPostprocessingParams`): what a UI shows.
 * Typed as `Canvas3DParams`, whose built-in effects may be absent from it
 */
export function getCanvas3DParams(effects: EffectList): typeof Canvas3DParams {
  return {
    ...Canvas3DParams,
    postprocessing: PD.Group(getPostprocessingParams(effects)),
  } as unknown as typeof Canvas3DParams;
}

/**
 * `props` (e.g. of a snapshot), its renamed params' old values mapped (`migrateCanvas3DProps`), normalized to the
 * canvas params (`PD.normalizeParams`, defaults for the missing
 * children), the post-processing values of effects not in `effects` (an outside effect not listed yet) kept as given:
 * a canvas keeps them until the effect is listed (`Canvas3D.effects`)
 */
export function normalizeCanvas3DProps(effects: EffectList | undefined, props: unknown): Partial<Canvas3DProps> {
  props = migrateCanvas3DProps(props);
  const params = effects ? getCanvas3DParams(effects) : Canvas3DParams;
  const normalized: Partial<Canvas3DProps> = PD.normalizeParams(params, props, 'children');
  const given = (props as Partial<Canvas3DProps> | undefined)?.postprocessing as Record<string, unknown> | undefined;
  if (!given || !normalized.postprocessing) return normalized;
  const postprocessing = normalized.postprocessing as Record<string, unknown>;
  for (const id of Object.keys(given)) if (!(id in postprocessing)) postprocessing[id] = given[id];
  // the priorities of the effects not listed too (the param's fields are the listed effects')
  const priority = given.priority as Record<string, number> | undefined;
  if (priority && typeof priority === 'object') {
    postprocessing.priority = { ...priority, ...(postprocessing.priority as Record<string, number> | undefined) };
  }
  return normalized;
}

/**
 * The value of `effect` (an effect's descriptor, `Canvas3D.effects`) in `props.postprocessing`, typed: an effect not
 * built in has no field of `Canvas3DProps`. Undefined where none is set (the effect not drawn)
 */
export function getEffectValue<V>(props: Canvas3DProps, effect: { readonly id: string; readonly param: PD.Base<V> }) {
  return (props.postprocessing as Record<string, unknown>)[effect.id] as V | undefined;
}

/**
 * The partial props setting the value of `effect` (`Canvas3D.setProps`, the plugin's `setCanvas3DProps`), typed: an
 * effect not built in has no field of `Canvas3DProps`
 */
export function effectProps<V>(
  effect: { readonly id: string; readonly param: PD.Base<V> },
  value: V,
): PartialCanvas3DProps {
  return { postprocessing: { [effect.id]: value } as PartialCanvas3DProps['postprocessing'] };
}

export type Canvas3DPrepareOptions = {
  /**
   * props other than the current ones, e.g. before setting them; its renderer props too (the colour space, the lights,
   * the colour marker: the objects' programs under the globals they give, from the scene's recorded signatures)
   */
  props?: Partial<Canvas3DProps>;
  /** also what the first interaction draws: picking, and marking as if objects were marked */
  interaction?: boolean;
};

/** Props of frames `Canvas3D.precompile` prepares for, with the context's transparency mode (the current by default) */
export type Canvas3DPrecompileProps = Partial<Canvas3DProps> & { transparency?: TransparencyMode };

export const DefaultCanvas3DAttribs = {
  trackball: DefaultTrackballControlsAttribs,
  xr: DefaultXRManagerAttribs,
  /**
   * prepare the frame and the first interaction (picking, marking) in idle time after the scene changed, so that the
   * first hover doesn't wait for compiling (`Canvas3D.prepare`)
   */
  warmUp: true,
};
export type Canvas3DAttribs = typeof DefaultCanvas3DAttribs;
export type PartialCanvas3DAttribs = {
  [K in keyof Canvas3DAttribs]?: Canvas3DAttribs[K] extends { name: string; params: any }
    ? Canvas3DAttribs[K]
    : Partial<Canvas3DAttribs[K]>;
};

/** What a canvas is created with besides its props and attribs */
export interface Canvas3DOptions {
  /**
   * The effects it draws (`Canvas3D.effects`, changed later there): the output chain's and the compose program's;
   * none where undefined (the built-in ones: `DefaultCanvasEffects`). A list given is the canvas's (e.g. a plugin's,
   * kept across its canvases), effects given are copied into a list of its own
   */
  readonly effects?: EffectList | Iterable<CanvasEffect>;
}

export { Canvas3DContext };

/** Can be used to create multiple Canvas3D objects */
interface Canvas3DContext {
  /** replaced by `setBackend` */
  readonly canvas?: HTMLCanvasElement;
  /** replaced by `setBackend` */
  readonly graphics: GraphicsContext;
  readonly input: InputObserver;
  /** replaced by `setBackend` */
  readonly passes: Passes;
  readonly attribs: Readonly<Canvas3DContext.Attribs>;
  readonly props: Readonly<Canvas3DContext.Props>;
  /**
   * A Canvas3D of this context, until the returned function: with several the canvas keeps its image between frames;
   * the others `requestDraw` when one is added, what they drew before is not kept
   */
  addInstance?: (requestDraw: () => void) => () => void;
  readonly contextLost?: Subject<now.Timestamp>;
  readonly contextRestored?: Subject<now.Timestamp>;
  /**
   * After `setBackend` replaced `graphics`, `canvas` and `passes`, while the previous context is still alive (it is
   * destroyed once the observers returned): consumers release what they created with it and create it again
   */
  readonly contextChanged?: Subject<Canvas3DContext.ContextChange>;
  readonly assetManager: AssetManager;
  readonly changed?: BehaviorSubject<undefined>;
  readonly pixelScale: number;
  /**
   * The drawing buffer's range in effect (`Props.displayRange` where the backend, browser and canvas support it,
   * `GraphicsContext.setDisplayRange`): `standard` where they don't
   */
  readonly displayRange?: DisplayRange;
  /** Whether the screen shows HDR now (`isHdrScreen`): with `displayRange`, why the range in effect is what it is */
  readonly hdrScreen?: boolean;

  syncPixelScale(): void;
  setProps: (props?: Partial<Canvas3DContext.Props>) => void;
  /**
   * Replaces the graphics context with that of the first of `backends` that can be created, on a new canvas element
   * taking the place of the current one (a canvas keeps the context type it gave out first), see `contextChanged`.
   * Resolves to false, keeping the current context, if none can be created, while presenting XR, without a canvas in
   * a document or while another change is in progress. While released (`release`), the backends are kept for `restore`,
   * which creates the context from them (resolves to true then, the canvas stays released).
   */
  setBackend?: (backends: readonly GraphicsBackendDescriptor[]) => Promise<boolean>;
  /**
   * Releases the graphics context on purpose, freeing its GPU resources (`GraphicsContext.release`, e.g. a canvas out of
   * view): reported as a loss (`contextLost`), but not restored until `restore`. False where it can't (see
   * `GraphicsContext.release`), while presenting XR or changing the backend.
   */
  release?: () => boolean;
  /**
   * Restores a released context (`release`) as after a loss, once the loss was reported (`contextLost`): resolves to
   * whether it was restored (`contextRestored`) within `ReleasedRestoreTimeoutMs`; not restored, it stays released
   */
  restore?: () => Promise<boolean>;
  /** Released (`release`) and not restored yet */
  readonly isReleased?: boolean;
  dispose: (options?: GraphicsDestroyOptions) => void;
}

namespace Canvas3DContext {
  export const DefaultAttribs = {
    powerPreference: 'high-performance' as WebGLContextAttributes['powerPreference'],
    failIfMajorPerformanceCaveat: false,
    /** true by default to avoid issues with Safari (Jan 2021) */
    antialias: true,
    /** true to support multiple Canvas3D objects with a single context */
    preserveDrawingBuffer: true,
    /**
     * Falls back to the next of the backends the context was created from when the context is lost for good (not
     * restored within `ContextRestoreTimeoutMs` while the page is visible, a restore that failed, or more than
     * `MaxContextLosses` losses within `ContextLossWindowMs`); each backend at most once, never back up the list
     */
    contextFallback: true,
    /**
     * The optional passes the context draws with (WBOIT, DPOIT, the volume pass, the clip ghost, illumination,
     * multi-sampling): a registry given is the context's (e.g. a plugin's, passes added or removed later drawn from
     * then on), a set is copied into a registry of its own; none where undefined (every one: `DefaultPasses`)
     */
    passes: undefined as PassRegistry | PassSet | undefined,

    handleResize: () => {},
  };
  export type Attribs = typeof DefaultAttribs;

  function passRegistryOf(passes: PassRegistry | PassSet | undefined) {
    return passes instanceof PassRegistry ? passes : new PassRegistry(passes);
  }

  export const Params = {
    resolutionMode: PD.Select('auto', PD.arrayToOptions(['auto', 'scaled', 'native'] as const)),
    pixelScale: PD.Numeric(1, { min: 0.1, max: 2, step: 0.05 }),
    pickScale: PD.Numeric(0.25, { min: 0.1, max: 1, step: 0.05 }),
    transparency: PD.Select('wboit', [
      ['blended', 'Blended'],
      ['wboit', 'Weighted, Blended'],
      ['dpoit', 'Depth Peeling'],
    ] as const),
    /**
     * The range the canvas shows (`DisplayRangeSetting`: the display transform), switched at runtime: the
     * drawing buffer's, shared by the context's canvases; `Canvas3DContext.displayRange` tells the range in effect.
     * Images and videos stay standard
     */
    displayRange: PD.Select<DisplayRangeSetting>('standard', DisplayRangeOptions, {
      label: 'Display range',
      description:
        'Automatic: on an HDR screen the light above white (emitters, bloom, the glow light) shown brighter than white, where the browser supports it (WebGPU); standard elsewhere. Extended: forced (on a standard screen worse than standard)',
    }),
  };
  export const DefaultProps = PD.getDefaultValues(Params);
  export type Props = PD.Values<typeof Params>;

  export interface ContextChange {
    readonly previous: GraphicsContext;
    /**
     * `switch`: `setBackend`; `fallback`: the previous context was lost for good (see `Attribs.contextFallback`);
     * `restore`: the previous context was lost and is replaced by a new one on the same canvas (`GraphicsContext.recreate`)
     */
    readonly reason: 'switch' | 'fallback' | 'restore';
  }

  /** time a lost context has to be restored while the page is visible, before falling back */
  export const ContextRestoreTimeoutMs = 3000;
  /**
   * time a released context has to be restored by `restore` while the page is visible: no fallback waits for it, and a
   * new device may take a while (a busy GPU process took over 6 s)
   */
  export const ReleasedRestoreTimeoutMs = 30_000;
  /** losses within `ContextLossWindowMs` beyond which the context counts as lost for good, even if restored */
  export const MaxContextLosses = 3;
  export const ContextLossWindowMs = 60_000;

  /** Calls `onTimeout` after `ms` of visible page (paused while hidden: browsers delay restores of background tabs) */
  function visibleTimeout(ms: number, onTimeout: () => void) {
    let timer: ReturnType<typeof setTimeout> | undefined;
    let remaining = ms;
    let started = 0;
    const hasDocument = typeof document !== 'undefined';
    const run = () => {
      if (timer !== undefined || (hasDocument && document.hidden)) return;
      started = Date.now();
      timer = setTimeout(() => {
        cancel();
        onTimeout();
      }, remaining);
    };
    const pause = () => {
      if (timer === undefined) return;
      clearTimeout(timer);
      timer = undefined;
      remaining = Math.max(0, remaining - (Date.now() - started));
    };
    const onVisibility = () => (document.hidden ? pause() : run());
    const cancel = () => {
      pause();
      if (hasDocument) document.removeEventListener('visibilitychange', onVisibility);
    };
    if (hasDocument) document.addEventListener('visibilitychange', onVisibility);
    run();
    return { cancel };
  }

  /**
   * The range in effect for `requested` on `graphics` (`GraphicsContext.setDisplayRange`; standard where it has none),
   * set on the passes: the canvas's draw pass then keeps the light above 1 to the drawing buffer. `auto`: extended where
   * the screen shows HDR (`isHdrScreen`; none without a canvas: standard)
   */
  function applyDisplayRange(
    graphics: GraphicsContext,
    passes: Passes,
    requested: DisplayRangeSetting,
    screen = true,
  ): DisplayRange {
    const asked: DisplayRange = requested === 'auto' ? (screen && isHdrScreen() ? 'extended' : 'standard') : requested;
    const range = graphics.setDisplayRange?.(asked) ?? 'standard';
    passes.draw.setExtended(range === 'extended');
    return range;
  }

  /** The pixel scale of the drawing buffer for `p`, see `resolutionMode` */
  export function getPixelScale(p: Props) {
    const scaled = p.pixelScale / (typeof window !== 'undefined' ? window?.devicePixelRatio || 1 : 1);
    if (p.resolutionMode === 'auto') {
      return isMobileBrowser() ? scaled : p.pixelScale;
    }
    return p.resolutionMode === 'native' ? p.pixelScale : scaled;
  }

  function getContextAttribs(a: Attribs, p: Props): GraphicsContextAttribs {
    return {
      powerPreference: a.powerPreference ?? 'default',
      failIfMajorPerformanceCaveat: a.failIfMajorPerformanceCaveat,
      antialias: a.antialias,
      preserveDrawingBuffer: a.preserveDrawingBuffer,
      pixelScale: getPixelScale(p),
    };
  }

  /** A canvas element to take the place of `canvas`, with its attributes (id, class, style) and size */
  function cloneCanvas(canvas: HTMLCanvasElement) {
    const next = canvas.ownerDocument.createElement('canvas');
    for (const { name, value } of Array.from(canvas.attributes)) next.setAttribute(name, value);
    next.width = canvas.width;
    next.height = canvas.height;
    return next;
  }

  /**
   * Creates the graphics context with the first available of `backends`, e.g.
   * `[WebGPUBackend, WebGL2Backend, WebGLBackend]`, see `createGraphicsContext`
   */
  export async function create(
    canvas: HTMLCanvasElement,
    assetManager: AssetManager,
    backends: readonly GraphicsBackendDescriptor[],
    attribs: Partial<Attribs> = {},
    props: Partial<Props> = {},
  ): Promise<Canvas3DContext> {
    const a = { ...DefaultAttribs, ...attribs };
    const p = { ...DefaultProps, ...props };
    const created = await createGraphicsContext(canvas, backends, getContextAttribs(a, p));
    if (!created) {
      throw new Error(`Could not create a graphics context with any of: ${backends.map((b) => b.id).join(', ')}`);
    }
    return fromGraphics(canvas, created.context, assetManager, a, p, backends);
  }

  /**
   * The context for `graphics`, a context created on `canvas` (e.g. by a backend descriptor, see `create`, or the WebGL
   * convenience `createWebGLCanvas3DContext` of `@molstar/graphics/canvas3d/webgl`); `backends`, the list it was
   * created from, for falling back when it is lost for good (see `Attribs.contextFallback`)
   */
  export function fromGraphics(
    _canvas: HTMLCanvasElement,
    _graphics: GraphicsContext,
    assetManager: AssetManager,
    attribs: Partial<Attribs> = {},
    props: Partial<Props> = {},
    backends: readonly GraphicsBackendDescriptor[] = [],
  ): Canvas3DContext {
    const a = { ...DefaultAttribs, ...attribs };
    const p = { ...DefaultProps, ...props };
    let canvas = _canvas;
    let graphics = _graphics;
    const syncPixelScale = () => {
      const pixelScale = getPixelScale(p);
      input.setPixelScale(pixelScale);
      graphics.setPixelScale(pixelScale);
    };

    const pixelScale = getPixelScale(p);
    const input = InputObserver.fromElement(canvas, { pixelScale, preventGestures: true });
    const passSet = passRegistryOf(a.passes);
    const createPasses = () =>
      new Passes(graphics, assetManager, passSet, { pickScale: p.pickScale, transparency: p.transparency });
    let passes = createPasses();
    let displayRange = applyDisplayRange(graphics, passes, p.displayRange);
    // `auto`: the range follows the screen (the window moved to another, HDR switched on or off)
    const hdrQuery = typeof matchMedia !== 'undefined' ? matchMedia('(dynamic-range: high)') : undefined;
    const onScreenChange = () => {
      if (p.displayRange !== 'auto') return;
      displayRange = applyDisplayRange(graphics, passes, p.displayRange);
      changed.next(undefined);
    };
    hdrQuery?.addEventListener?.('change', onScreenChange);

    // debugging: hold down shift+ctrl+alt and press any mouse button to lose the context, which is then restored
    const simulateContextLoss = (e: MouseEvent) => {
      if (!e.shiftKey || !e.ctrlKey || !e.altKey) return;
      if (graphics.simulateContextLoss()) console.log('lose context');
    };
    if (isDebugMode) canvas.addEventListener('mousedown', simulateContextLoss, false);

    // the losses the context reports (on WebGL from the events of the canvas); a lost context is replaced by a new one
    // on the same canvas once that can be created, and everything is built again on it as after a backend switch
    // (`contextChanged` with `restore`)
    const contextLost = new Subject<now.Timestamp>();
    const contextRestored = new Subject<now.Timestamp>();
    // fallback: the backend in use, those lost for good or that couldn't be created (never tried again), the times
    // of recent losses
    let current = backends.find((b) => b.id === _graphics.capabilities.backend);
    const failed = new Set<GraphicsBackendDescriptor>();
    let losses: number[] = [];
    let pendingRestore: { cancel: () => void } | undefined;
    /** lost on purpose (`release`): restored by `restore`, not on the loss */
    let released = false;
    /** backends set while released (`setBackend`), for `restore` */
    let backendsOnRestore: readonly GraphicsBackendDescriptor[] | undefined;

    const fallback = (why: string) => {
      if (!a.contextFallback || changing) return;
      if (current) failed.add(current);
      // only further down the list, each backend once: no loop back to a lost one
      const start = current ? backends.indexOf(current) + 1 : 0;
      const candidates = backends.slice(start).filter((b) => !failed.has(b));
      if (candidates.length === 0) {
        console.error(`Graphics context ${why}, no backend left to fall back to`);
        return;
      }
      console.warn(`Graphics context ${why}, falling back to ${candidates.map((b) => b.id).join(', ')}`);
      changeBackend(candidates, 'fallback').then((ok) => {
        if (!ok) console.error(`Graphics context ${why}, falling back failed`);
      });
    };

    const onContextLost = (t: now.Timestamp) => {
      if (isDebugMode) console.log(released ? 'context released' : 'context lost');
      contextLost.next(t);
      pendingRestore?.cancel();
      if (released) return;
      const time = Date.now();
      losses = losses.filter((l) => time - l < ContextLossWindowMs);
      losses.push(time);
      if (losses.length > MaxContextLosses) {
        fallback(`lost ${losses.length} times within ${ContextLossWindowMs / 1000} s`);
        return;
      }
      recreateLost();
    };

    /**
     * Replaces the lost context with a new one on the same canvas, falling back when that fails or takes too long; a
     * released context (`restore`) stays released instead, to be restored later
     */
    const recreateLost = (wasReleased = false): Promise<boolean> => {
      let settled = false;
      let done!: (restored: boolean) => void;
      const result = new Promise<boolean>((resolve) => {
        done = resolve;
      });
      const failed = (why: string) => {
        if (wasReleased) released = true;
        else fallback(why);
        done(false);
      };
      const timeoutMs = wasReleased ? ReleasedRestoreTimeoutMs : ContextRestoreTimeoutMs;
      const timeout = visibleTimeout(timeoutMs, () => {
        if (settled) return;
        settled = true;
        failed(`not restored within ${timeoutMs / 1000} s`);
      });
      pendingRestore = {
        cancel: () => {
          // also by `replaceContext` once restored (settled then)
          if (!settled) done(false);
          settled = true;
          timeout.cancel();
        },
      };
      const lost = graphics;
      graphics.recreate().then(
        (next) => {
          if (settled || lost !== graphics || !next) {
            next?.destroy({ doNotForceWebGLContextLoss: true });
            if (!settled && lost === graphics) {
              settled = true;
              timeout.cancel();
              failed('not restored');
            }
            done(false);
            return;
          }
          settled = true;
          timeout.cancel();
          const restored = replaceContext({ canvas, graphics: next, backend: current }, 'restore');
          if (isDebugMode) console.log(restored ? 'context restored' : 'context not restored');
          if (restored) contextRestored.next(now());
          else failed('not restored');
          done(restored);
        },
        (e) => {
          // a context that can't be made again: not restored (no unhandled rejection)
          console.error('Graphics context not restored', e);
          if (!settled && lost === graphics) {
            settled = true;
            timeout.cancel();
            failed('not restored');
          }
          done(false);
        },
      );
      return result;
    };

    const subscribeContext = () => [graphics.contextLost.subscribe(onContextLost)];
    let contextSubs = subscribeContext();

    const changed = new BehaviorSubject<undefined>(undefined);
    const contextChanged = new Subject<ContextChange>();
    // a pass added or removed: the transparency mode resolved again, the canvases follow (`changed`)
    const passSetSub = passSet.changed.subscribe(() => {
      passes.draw.syncPasses();
      changed.next(undefined);
    });

    let changing = false;
    type NextContext = { canvas: HTMLCanvasElement; graphics: GraphicsContext; backend?: GraphicsBackendDescriptor };

    /**
     * Puts `next` in place of the current context and notifies `contextChanged`, then destroys the previous one (a
     * restore keeps the canvas: the lost context is dropped without GPU calls)
     */
    const replaceContext = (next: NextContext, reason: ContextChange['reason']): boolean => {
      // a new canvas takes the place of the current one in the document; a restore keeps the canvas (no parent needed)
      if ((next.canvas !== canvas && !canvas.parentNode) || graphics.xr.isPresenting()) {
        next.graphics.destroy(reason === 'restore' ? { doNotForceWebGLContextLoss: true } : undefined);
        return false;
      }
      const previous = graphics;
      for (const s of contextSubs) s.unsubscribe();
      canvas.removeEventListener('mousedown', simulateContextLoss, false);
      if (next.canvas !== canvas) canvas.replaceWith(next.canvas);

      canvas = next.canvas;
      graphics = next.graphics;
      updatePreserveDrawingBuffer();
      input.setElement(canvas);
      if (isDebugMode) canvas.addEventListener('mousedown', simulateContextLoss, false);
      contextSubs = subscribeContext();
      // the old passes' assets: released by the canvas once the new ones drew (`Canvas3D`, `retiredPasses`)
      passes = createPasses();
      displayRange = applyDisplayRange(graphics, passes, p.displayRange);
      syncPixelScale();
      pendingRestore?.cancel();
      pendingRestore = undefined;
      released = false;
      // a new backend starts without losses, a restore keeps counting them
      if (reason !== 'restore') losses = [];
      if (next.backend) {
        const { backend } = next;
        current = backends.includes(backend) ? backend : backends.find((b) => b.id === backend.id);
      }

      contextChanged.next({ previous, reason });
      // also a released context replaced by `restore` with other backends
      previous.destroy(reason === 'restore' || previous.isContextLost ? { lost: true } : undefined);
      return true;
    };

    /** set by `dispose`: a backend change finishing afterwards frees what it made and changes nothing */
    let disposed = false;

    const changeBackend = async (
      candidates: readonly GraphicsBackendDescriptor[],
      reason: ContextChange['reason'],
    ): Promise<boolean> => {
      if (disposed || changing || !canvas.parentNode || graphics.xr.isPresenting()) return false;
      changing = true;
      try {
        // each backend on a fresh canvas: a failed backend may leave its context type on the canvas
        let next: NextContext | undefined;
        for (const backend of candidates) {
          const nextCanvas = cloneCanvas(canvas);
          const created = await createGraphicsContext(nextCanvas, [backend], getContextAttribs(a, p));
          if (disposed) {
            created?.context.destroy();
            return false;
          }
          if (created) {
            next = { canvas: nextCanvas, graphics: created.context, backend };
            break;
          }
          // not tried again by a fallback
          if (reason === 'fallback') failed.add(backend);
        }
        return next ? replaceContext(next, reason) : false;
      } finally {
        changing = false;
      }
    };
    const instances = new Set<() => void>();
    const updatePreserveDrawingBuffer = () => graphics.setPreserveDrawingBuffer?.(instances.size > 1);
    const addInstance = (requestDraw: () => void) => {
      instances.forEach((draw) => draw());
      instances.add(requestDraw);
      updatePreserveDrawingBuffer();
      return () => {
        instances.delete(requestDraw);
        updatePreserveDrawingBuffer();
      };
    };

    const setBackend = async (candidates: readonly GraphicsBackendDescriptor[]) => {
      // a released canvas (e.g. out of view) gets no live context before `restore`
      if (released && !changing) {
        backendsOnRestore = candidates;
        return true;
      }
      return changeBackend(candidates, 'switch');
    };

    return {
      get canvas() {
        return canvas;
      },
      get graphics() {
        return graphics;
      },
      input,
      get passes() {
        return passes;
      },
      attribs: a,
      addInstance,
      get props() {
        return { ...p };
      },
      contextLost,
      contextRestored,
      contextChanged,
      assetManager,
      changed,
      get pixelScale() {
        return getPixelScale(p);
      },
      get displayRange() {
        // as the context has it now: a canvas configured on its first frame may not have confirmed the range asked
        return graphics.getDisplayRange?.() ?? displayRange;
      },
      get hdrScreen() {
        return isHdrScreen();
      },

      syncPixelScale,
      setProps: (props?: Partial<Props>) => {
        if (!props) return;

        let hasChanged = false;
        let pixelScaleNeedsUpdate = false;

        if (props.resolutionMode !== undefined && props.resolutionMode !== p.resolutionMode) {
          p.resolutionMode = props.resolutionMode;
          pixelScaleNeedsUpdate = true;
        }

        if (props.pixelScale !== undefined && props.pixelScale !== p.pixelScale) {
          p.pixelScale = props.pixelScale;
          pixelScaleNeedsUpdate = true;
        }

        if (pixelScaleNeedsUpdate) {
          syncPixelScale();
          a.handleResize();
          hasChanged = true;
        }

        if (props.pickScale !== undefined && props.pickScale !== p.pickScale) {
          p.pickScale = props.pickScale;
          passes.setPickScale(props.pickScale);
          hasChanged = true;
        }

        if (props.transparency !== undefined && props.transparency !== p.transparency) {
          p.transparency = props.transparency;
          passes.setTransparency(props.transparency);
          hasChanged = true;
        }

        if (props.displayRange !== undefined && props.displayRange !== p.displayRange) {
          p.displayRange = props.displayRange;
          displayRange = applyDisplayRange(graphics, passes, p.displayRange);
          hasChanged = true;
        }

        if (hasChanged) changed.next(undefined);
      },
      setBackend,
      release: () => {
        if (released || changing || graphics.isContextLost || graphics.xr.isPresenting()) return false;
        released = true;
        if (graphics.release()) return true;
        released = false;
        return false;
      },
      restore: async () => {
        if (!released || changing || !graphics.isContextLost) return false;
        const backends = backendsOnRestore;
        backendsOnRestore = undefined;
        if (backends) {
          // the backends set while released; the current one restored if none of them can be created
          if (await changeBackend(backends, 'switch')) {
            contextRestored.next(now());
            return true;
          }
          if (!released || changing || !graphics.isContextLost) return false;
        }
        released = false;
        return recreateLost(true);
      },
      get isReleased() {
        return released;
      },
      dispose: (options?: GraphicsDestroyOptions) => {
        disposed = true;
        passSetSub.unsubscribe();
        hdrQuery?.removeEventListener?.('change', onScreenChange);
        input.dispose();

        canvas.removeEventListener('mousedown', simulateContextLoss, false);
        for (const s of contextSubs) s.unsubscribe();
        pendingRestore?.cancel();
        graphics.destroy(options);

        contextLost.complete();
        contextRestored.complete();
        contextChanged.complete();
        changed.complete();
      },
    };
  }

  /**
   * The context for `graphics` without a canvas or input (e.g. a host's WebGPU device, Node): frames go to the
   * drawing buffer the backend keeps without a canvas, or to an output (`Canvas3D.setOutput`, a target from outside,
   * `GraphicsContext.wrapTarget`); input events are the host's (`InputObserver.create`, none). A lost context is
   * replaced where the backend can create one without a canvas (`GraphicsContext.recreate`: WebGPU devices), and
   * Canvas3D is built again on it (`contextChanged` with `restore`); a released one (`release`) only on `restore`.
   * `owned` false: `graphics` stays its caller's, left when the context is disposed (a replacement after a loss is the
   * context's own)
   */
  export function fromGraphicsWithoutCanvas(
    graphics: GraphicsContext,
    assetManager: AssetManager,
    props: Partial<Props> = {},
    options: { passes?: PassRegistry | PassSet; owned?: boolean } = {},
  ): Canvas3DContext {
    const owned = options.owned ?? true;
    const input = InputObserver.create();
    const attribs = { ...DefaultAttribs };
    const p = { ...DefaultProps, ...props };
    let current = graphics;
    const passSet = passRegistryOf(options.passes);
    let passes = new Passes(current, assetManager, passSet, p);
    let displayRange = applyDisplayRange(current, passes, p.displayRange, false);
    const pixelScale = 1;
    const syncPixelScale = () => {};
    const changed = new BehaviorSubject<undefined>(undefined);
    const passSetSub = passSet.changed.subscribe(() => {
      passes.draw.syncPasses();
      changed.next(undefined);
    });
    /**
     * As the canvas context's: the passes take the pick scale and transparency (`Canvas3D` follows `changed`); the
     * resolution props are kept, a context without a canvas draws at its size
     */
    const setProps = (next?: Partial<Props>) => {
      if (!next) return;
      let hasChanged = false;
      if (next.resolutionMode !== undefined) p.resolutionMode = next.resolutionMode;
      if (next.pixelScale !== undefined) p.pixelScale = next.pixelScale;
      if (next.pickScale !== undefined && next.pickScale !== p.pickScale) {
        p.pickScale = next.pickScale;
        passes.setPickScale(next.pickScale);
        hasChanged = true;
      }
      if (next.transparency !== undefined && next.transparency !== p.transparency) {
        p.transparency = next.transparency;
        passes.setTransparency(next.transparency);
        hasChanged = true;
      }
      if (next.displayRange !== undefined && next.displayRange !== p.displayRange) {
        p.displayRange = next.displayRange;
        displayRange = applyDisplayRange(current, passes, p.displayRange, false);
        hasChanged = true;
      }
      if (hasChanged) changed.next(undefined);
    };
    const contextLost = new Subject<now.Timestamp>();
    const contextRestored = new Subject<now.Timestamp>();
    const contextChanged = new Subject<ContextChange>();
    let released = false;
    /** set by `dispose`: a replacement finishing afterwards is destroyed, not installed */
    let disposed = false;
    const replace = (lost: GraphicsContext) =>
      lost.recreate().then(
        (next) => {
          if (disposed) {
            next?.destroy();
            return false;
          }
          if (!next || lost !== current) {
            next?.destroy({ lost: true });
            return false;
          }
          contextLostSub.unsubscribe();
          current = next;
          passes = new Passes(current, assetManager, passSet, p);
          displayRange = applyDisplayRange(current, passes, p.displayRange, false);
          contextLostSub = watch(current);
          contextChanged.next({ previous: lost, reason: 'restore' });
          lost.destroy({ lost: true });
          contextRestored.next(now());
          return true;
        },
        (e) => {
          // a context that can't be made again: not restored (no unhandled rejection from the loss's watch)
          console.error('Graphics context not restored', e);
          return false;
        },
      );
    const watch = (lost: GraphicsContext) =>
      lost.contextLost.subscribe((t) => {
        contextLost.next(t);
        if (!released) replace(lost);
      });
    let contextLostSub = watch(current);
    return {
      get graphics() {
        return current;
      },
      input,
      get passes() {
        return passes;
      },
      attribs,
      props: p,
      contextLost,
      contextRestored,
      contextChanged,
      assetManager,
      changed,
      pixelScale,
      get displayRange() {
        return current.getDisplayRange?.() ?? displayRange;
      },
      // no screen: `auto` standard
      hdrScreen: false,
      syncPixelScale,
      setProps,
      release: () => {
        if (released || current.isContextLost) return false;
        released = true;
        if (current.release()) return true;
        released = false;
        return false;
      },
      restore: async () => {
        if (!released || !current.isContextLost) return false;
        released = false;
        const restored = await replace(current);
        if (!restored) released = true;
        return restored;
      },
      get isReleased() {
        return released;
      },
      dispose: () => {
        disposed = true;
        contextLostSub.unsubscribe();
        passSetSub.unsubscribe();
        input.dispose();
        if (owned || current !== graphics) {
          current.destroy();
        } else {
          // the caller's context outlives the passes: their targets freed on it
          passes.destroy();
        }
        contextLost.complete();
        contextRestored.complete();
        contextChanged.complete();
        changed.complete();
      },
    };
  }
}

export { Canvas3D };

export interface Canvas3DCameraResetOptions {
  durationMs?: number;
  snapshot?: Camera.SnapshotProvider;
  keyframes?: CameraTransitionManager.TransitionKeyframes;
  easing?: EasingFunction;
  trajectory?: TransitionTrajectory;
}

interface Canvas3D {
  /** replaced when the context's backend changes, see `contextChanged` */
  readonly graphics: GraphicsContext;
  /**
   * After the graphics context changed (`Canvas3DContext.setBackend`) and the scene was rebuilt on it: render objects
   * are drawn again as they are (textures loaded from data transferred), representations create and update visuals
   * with the new context (`Representation.setGraphics`) and are updated, which creates again what was rendered or
   * computed with the previous context (e.g. GPU surfaces) and geometry relying on what the new context lacks; image
   * passes (`getImagePass`) follow. Render objects of no representation that hold such textures are not drawn anymore
   * (`dropped`).
   */
  readonly contextChanged: Subject<Canvas3D.ContextChange>;
  /** What the graphics context reports as not getting the GPU memory it needed (`GraphicsResources.outOfMemory`) */
  readonly outOfMemory: Subject<string>;
  /**
   * A representation the canvas updated itself that failed (for a new graphics context: `contextChanged`), and why:
   * not its owner's update (a state's reports its own), so its owner told here (an app's log)
   */
  readonly representationFailed: Subject<Canvas3D.RepresentationFailure>;

  add(repr: Representation.Any): void;
  remove(repr: Representation.Any): void;
  /**
   * This function must be called if animate() is not set up so that add/remove actions take place.
   */
  commit(isSynchronous?: boolean): void;
  /**
   * Function for external "animation" control
   * Calls commit. `manualDraw`: no frame drawn, a changed scene's neither; the caller draws (`renderView`)
   */
  tick(
    t: now.Timestamp,
    options?: { isSynchronous?: boolean; manualDraw?: boolean; updateControls?: boolean; xrFrame?: XRFrame },
  ): void;
  /** in a fresh scene frame's `frameStarted` with `keepBoundingSphere`: drawn by that frame, no frame forced after */
  update(repr?: Representation.Any, keepBoundingSphere?: boolean): void;
  clear(): void;
  syncVisibility(): void;

  requestDraw(): void;
  /** Where frames go, see `setOutput` */
  readonly output: 'drawing-buffer' | RenderTarget;
  /**
   * Where frames go (`RenderContext.output`): the drawing buffer (the default), or a target of the drawing buffer's
   * size, e.g. over an outside texture (`GraphicsContext.wrapTarget`); a change draws the next frame whole. Marking's
   * redraws go where the last frame went. A context change (`contextChanged`) puts it back to the drawing buffer: the
   * target was the old context's, the host wraps its target of the new one and sets it again
   */
  setOutput(output: 'drawing-buffer' | RenderTarget): void;
  /**
   * What the last frame of the scene drew (`FrameProducts`: the image before marking, the depths, SSAO), valid until
   * the next; undefined before the first frame and after the context changed
   */
  readonly products: FrameProducts | undefined;
  /**
   * After a frame whose products are other textures, or of another storage generation, than the frame's before
   * (resized, released, other props, a new context): a holder of their handles reads them again
   */
  readonly productsChanged: Subject<FrameProducts>;
  /**
   * A host's draws at the points of the frame (`LayerPoint`); with the platform's handles only through
   * `createCanvas3DComposition`. A change draws from the next frame on: `requestDraw`
   */
  readonly layers: Canvas3DLayers;
  /**
   * Makes the pipelines and resources frames with the props draw ready without drawing anything (see `PassBuilder`);
   * resolves when they are
   */
  prepare(options?: Canvas3DPrepareOptions): Promise<void>;
  /**
   * Makes the programs and pipelines ready that frames with each of `props` (the current ones by default) draw the
   * objects of `list` with, before the objects exist (e.g. the snapshots of a state, before they are applied), including
   * the first interaction; as this device draws them (e.g. blended transparency where the props' mode is not supported).
   * The programs are kept until the next call; entries of unknown kinds are skipped. Resolves when they are ready
   */
  precompile(list: PrecompileList, props?: readonly Canvas3DPrecompileProps[]): Promise<void>;
  /**
   * Starts compiling, in the background, what the next frames with the current props need to draw objects of `list`
   * that `owner` (a representation) is building, e.g. its transform's signatures with its data before it builds, so
   * that compiling overlaps building. Requests until the caller awaits are planned together; their programs are kept
   * until each owner was added (`add`) and committed and the work is ready. Not where compiling blocks the main thread
   * (`parallelCompile`)
   */
  prepareObjects(owner: object, list: PrecompileList): void;
  /** The objects drawn since the last reset (`resetPrecompileList`), as signatures, see `precompile` */
  getPrecompileList(): PrecompileList;
  resetPrecompileList(): void;
  /**
   * Whether the last tick found nothing to do: nothing drawn, and nothing it would draw or complete next (`wantsFrames`
   * false); under `manualDraw` too, where the caller draws (`renderView`). A loop may stop asking for frames while it
   * stays idle (`PluginAnimationLoop`, `PluginConfig.General.PauseLoopWhenIdle`) and ask again on `wake`. Code that
   * changes the scene or the camera past this API must call `requestDraw`.
   */
  readonly isIdle: boolean;
  /** Fires once after an idle tick when something gives the next tick work: a draw requested, input, a scene, camera or props change. */
  readonly wake: Observable<void>;
  /**
   * Whether the canvas needs further ticks without a change from outside, now (not as of the last tick): a frame to
   * draw (requested, a resize, a camera transition, the controls moving, an interaction, an animation, the scene to
   * commit, the marks to resolve, accumulating: temporal multi-sampling, illumination, marking's samples, XR) or work a
   * tick completes (a hover pick, a Hi-Z readback, frames held for new props). A host driving the loop ticks while it
   * is true (`tick` with `manualDraw`, then `renderView`)
   */
  readonly wantsFrames: boolean;
  /**
   * The progress of an accumulating image (temporal multi-sampling's samples, illumination's iterations) drawn over
   * frames; undefined where none accumulates
   */
  readonly accumulation: { readonly done: number; readonly total: number } | undefined;
  /**
   * Before a frame records its passes: the frame (its views' cameras, without the samples' jitter), also for marking's
   * redraws over the last one (`Canvas3DFrame.kind`); one object filled per frame, valid in the callback only
   */
  readonly frameStarted: Observable<Canvas3DFrame>;
  /**
   * After a frame recorded its passes (not completed on the GPU: `GraphicsContext.waitForGpuCommandsComplete`), with
   * what it drew (`Canvas3DFrame.products`); as `frameStarted`, besides the timestamp-only `didDraw`
   */
  readonly frameDrawn: Observable<Canvas3DFrame>;
  /**
   * Draws a frame now where one is due (something changed, accumulating; `force`: in any case), recorded synchronously
   * (inside a host's frame scope, `GraphicsContext.beginFrame`), and runs the interaction's picks; returns whether it
   * drew. For a host's own loop after `tick(t, { manualDraw: true })`; `tick` without `manualDraw` calls it. `plan`: the
   * frame composed by the host of the draw pass's parts (`ViewPlan`, `DrawPass.planFrame`) in place of the default
   * one, drawn whole (no multi-sampling or illumination accumulated, no marking redrawn over an earlier image)
   */
  renderView(options?: { force?: boolean; isSynchronous?: boolean; plan?: ViewPlan }): boolean;
  /**
   * The ids drawn at `points` (window CSS pixels, top-left origin, as `identify`; exactly there), undefined where
   * nothing; batched: one pick drawn and read for all (at the pick resolution, `pickScale`), asynchronous on every
   * backend. Only what is pickable; a host's own content is the host's to resolve
   */
  queryIds(points: readonly Vec2[]): Promise<(PickingId | undefined)[]>;
  /**
   * The view depth at `points` (as `queryIds`): the distance along the view direction (an eye's in stereo) in the
   * world's units, undefined where nothing pickable is drawn; compare with an anchor's (`-(view * anchor).z`, the
   * frame's `Canvas3DFrameView.view`) to hide what is behind the molecule. From the pick pass's read, as `queryIds`
   * (called in one tick, both share it)
   */
  queryDepth(points: readonly Vec2[]): Promise<(number | undefined)[]>;

  /** Reset the timers, used by "animate" */
  resetTime(t: number): void;
  animate(): void;
  /**
   * Pause animation loop and optionally any rendering
   * @param noDraw pause any rendering (drawPaused = true)
   */
  pause(noDraw?: boolean): void;
  /** Sets drawPaused = false without starting the built in animation loop */
  resume(): void;
  /**
   * Frames wait until `until` settles (the last frame stays shown), for at most `maxMs` (1000), as they wait for new
   * props to be prepared: a change made in steps (a state update rebuilding representations, then their own transforms
   * put back) drawn once it is whole. The animation loop and any pause are left as they are.
   */
  holdFrames(until: Promise<unknown>, maxMs?: number): void;

  requestAnimationFrame(callback: FrameRequestCallback | XRFrameRequestCallback): number;
  cancelAnimationFrame(handle: number): void;

  /**
   * The pick data at `target`, `undefined` if nothing is there. Read in the same call where the backend reads
   * synchronously (WebGL); elsewhere (WebGPU) `'pending'` until a read started for the current scene and camera has
   * returned: `asyncIdentify(target)?.wait()` resolves then
   */
  identify(target: Vec2 | Ray3D): PickResult;
  /**
   * Starts reading the pick data at `target`, on every backend: poll the result with `tryGet` (e.g. per frame, as hover
   * and clicks do) or await it with `wait`
   */
  asyncIdentify(target: Vec2 | Ray3D): AsyncPickData | undefined;
  mark(loci: Representation.Loci, action: MarkerAction): void;
  getLoci(pickingId: PickingId | undefined): Representation.Loci;

  notifyDidDraw: boolean;
  readonly didDraw: BehaviorSubject<now.Timestamp>;
  readonly commited: BehaviorSubject<now.Timestamp>;
  readonly commitQueueSize: BehaviorSubject<number>;
  readonly reprCount: BehaviorSubject<number>;
  readonly resized: BehaviorSubject<any>;

  handleResize(): void;
  /** performs handleResize on the next animation frame */
  requestResize(): void;
  /** Focuses camera on scene's bounding sphere, centered and zoomed. */
  requestCameraReset(options?: Canvas3DCameraResetOptions): void;
  readonly camera: Camera;
  readonly boundingSphere: Readonly<Sphere3D>;
  readonly boundingSphereVisible: Readonly<Sphere3D>;
  setProps(
    props: PartialCanvas3DProps | ((old: Canvas3DProps) => Partial<Canvas3DProps> | void),
    doNotRequestDraw?: boolean /* = false */,
  ): void;
  setAttribs(attribs: PartialCanvas3DAttribs): void;
  getImagePass(props: Partial<ImageProps>): ImagePass;
  getRenderObjects(): GraphicsRenderObject[];

  /**
   * The effects the canvas draws (`Canvas3DOptions.effects`), each by its id, its key in `props.postprocessing`; to
   * add, remove or replace one. Of an effect not listed, the value is kept as given (in `props`) and drawn once listed
   */
  readonly effects: EffectList;

  /** Returns a copy of the current Canvas3D instance props */
  readonly props: Readonly<Canvas3DProps>;
  readonly attribs: Readonly<Canvas3DAttribs>;
  readonly input: InputObserver;
  readonly stats: RendererStats;
  readonly interaction: Canvas3dInteractionHelper['events'];

  readonly debugRegistry: DebugRegistry;

  readonly xr: {
    request(): Promise<void>;
    end(): Promise<void>;
    readonly isSupported: BehaviorSubject<boolean>;
    readonly isPresenting: BehaviorSubject<boolean>;
    readonly requestFailed: Subject<string>;
  };

  dispose(): void;
}

const requestAnimationFrame =
  typeof window !== 'undefined'
    ? window.requestAnimationFrame
    : (f: (time: number) => void) => setImmediate(() => f(Date.now())) as unknown as number;
const cancelAnimationFrame =
  typeof window !== 'undefined'
    ? window.cancelAnimationFrame
    : (handle: number) => clearImmediate(handle as unknown as NodeJS.Immediate);

/** Longest time frames wait for the work a props change started, see `holdFramesUntilPrepared` */
const MaxFrameHoldMs = 1000;
/**
 * Longest time frames wait for the pipelines of objects a commit added (`prepareObjects` requested them while they
 * built): a representation appears whole rather than in parts (spheres before their cylinders) where they compile
 * within it (most do, 50-100 ms), without stalling the canvas long for a large one (a 3j3q cartoon, 1.1 s)
 */
const MaxCommitHoldMs = 200;

function syncCanvasBackground(canvas: HTMLCanvasElement | undefined, canvasProps: Canvas3DProps) {
  // A HeadlessPluginContext has no HTML canvas to style.
  if (!canvas) return;
  if (canvasProps.transparentBackground && canvasProps.checkeredTransparentBackground) {
    Object.assign(canvas.style, {
      'background-image':
        'linear-gradient(45deg, lightgrey 25%, transparent 25%, transparent 75%, lightgrey 75%, lightgrey), linear-gradient(45deg, lightgrey 25%, transparent 25%, transparent 75%, lightgrey 75%, lightgrey)',
      'background-size': '60px 60px',
      'background-position': '0 0, 30px 30px',
    });
  } else {
    Object.assign(canvas.style, {
      'background-image': '',
      'background-size': '',
      'background-position': '',
    });
  }
}

namespace Canvas3D {
  export interface ContextChange {
    readonly dropped: readonly GraphicsRenderObject[];
    /** `switch` (`Canvas3DContext.setBackend`) or `fallback` (the previous context was lost for good) */
    readonly reason: Canvas3DContext.ContextChange['reason'];
  }

  /** A representation the canvas updated itself that failed (`Canvas3D.representationFailed`) */
  export interface RepresentationFailure {
    readonly repr: Representation.Any;
    readonly error: unknown;
    /** `context`: updated for a new graphics context (`contextChanged`) */
    readonly reason: 'context';
  }

  export type HoverEvent = Canvas3dHoverEvent;
  export type DragEvent = Canvas3dDragEvent;
  export type ClickEvent = Canvas3dClickEvent;

  export function create(
    ctx: Canvas3DContext,
    props: Partial<Canvas3DProps> = {},
    attribs: Partial<Canvas3DAttribs> = {},
    options: Canvas3DOptions = {},
  ): Canvas3D {
    const { input, assetManager, contextLost } = ctx;
    let { graphics, passes, canvas } = ctx;
    /**
     * Passes replaced with a new context, disposed once the new ones drew (their background holding its assets by
     * then: released earlier, a skybox's or an image's would be removed and fetched again)
     */
    let retiredPasses: Passes | undefined;
    const removeInstance = ctx.addInstance?.(() => requestDraw());
    const p: Canvas3DProps = { ...deepClone(DefaultCanvas3DParams), ...deepClone(props) };
    const effects = options.effects instanceof EffectList ? options.effects : new EffectList(options.effects);
    /** the values of the effects not listed (`EffectList.apply`), applied once listed; in `props` as given */
    const keptEffects: Record<string, any> = {};
    let supportedPropsLimiter = createSupportedPropsLimiter(graphics);
    /** the effects not listed turned off (kept), those listed applied, the features unsupported turned off */
    function limitToSupported(p: Canvas3DProps) {
      effects.apply(p.postprocessing, keptEffects);
      supportedPropsLimiter(p, effects.all, passes.set);
    }
    limitToSupported(p);
    /**
     * Linear colour needs half-float colour targets (8-bit linear bands in the darks): display where the
     * context has none it filters, said once
     */
    let linearNoted = false;
    function limitColorSpace<R extends { colorSpace?: ColorSpace }>(r: R): R {
      if (r.colorSpace !== 'linear' || getHdrColorType(graphics) !== 'uint8') return r;
      if (!linearNoted) console.info('Not supported by the graphics backend, turned off: linear colour space');
      linearNoted = true;
      return { ...r, colorSpace: 'display' };
    }
    p.renderer = limitColorSpace(p.renderer);
    const a = { ...deepClone(DefaultCanvas3DAttribs), ...deepClone(attribs) };

    const reprCount = new BehaviorSubject(0);
    const interactionEvent = new Subject<void>();

    let startTime = now();
    const didDraw = new BehaviorSubject<now.Timestamp>(0 as now.Timestamp);
    const productsChanged = new Subject<FrameProducts>();
    /** the last frame's products (`Canvas3D.products`) */
    let products: FrameProducts | undefined;
    /** the resources of the products last announced (`productsChanged`) */
    const announcedProducts = new FrameProductTable();
    const commited = new BehaviorSubject<now.Timestamp>(0 as now.Timestamp);
    const commitQueueSize = new BehaviorSubject<number>(0);

    // the frame (`props.viewport`) and what of it is drawn: its part inside the drawing buffer (`updateViewport`)
    const viewFrame = Viewport.create(0, 0, 128, 128);
    const viewCrop = Camera.Crop();
    const tmpViewport = Viewport.zero();
    let x = 0;
    let y = 0;
    let width = 128;
    let height = 128;

    let forceNextRender = false;
    /** only the output-phase effects asked for a frame (`EffectView.requestOutputFrame`): not the scene */
    let outputFrameRequested = false;
    let currentTime = 0;

    // The idle state (`isIdle`): set by a tick that found nothing to do, cleared, with one `wake`, by whatever gives the
    // next tick work.
    let idle = false;
    let drewInTick = false;
    /** whether the last frame drawn was a host's (`renderView`'s `plan`) */
    let lastPlanned = false;
    const wake = new Subject<void>();
    const frameEvents = createCanvas3DFrameEvents();
    function busy() {
      if (!idle) return;
      idle = false;
      wake.next();
    }
    // bumped once per render() call; spans stereo eyes and multi-sample jitter
    // sub-renders of that call, so their cull results can be safely reused
    let frame: Frame = createFrame();
    let output: 'drawing-buffer' | RenderTarget = 'drawing-buffer';

    syncCanvasBackground(canvas, p);
    updateViewport();
    const scene = Scene.create(graphics, passes.draw.transparency, {
      dColorMarker: isMaterialColorMarker(p.renderer, p.marking),
      // `props.renderer` may be partial (shallow merge above); the renderer fills in its defaults
      dLightCount: Math.min(p.renderer.light?.length ?? RendererParams.light.defaultValue.length, MaxLightCount),
      dLinearColor: p.renderer.colorSpace === 'linear',
    });

    function getSceneRadius() {
      return scene.boundingSphere.radius * p.sceneRadiusFactor;
    }

    const camera = new Camera(
      {
        position: Vec3.create(0, 0, 100),
        mode: p.camera.mode,
        fog: p.cameraFog.name === 'on' ? p.cameraFog.params.intensity : 0,
        clipNear: p.cameraClipping.near,
        clipFar: p.cameraClipping.far,
        minNear: p.cameraClipping.minNear,
        fov: degToRad(p.camera.fov),
      },
      { x, y, width, height },
    );
    const stereoCamera = new StereoCamera(camera, p.camera.stereo.params);

    const controls = TrackballControls.create(input, camera, scene, p.trackball, a.trackball);
    const helper = new Helper(graphics, scene, p);
    /** the depth pyramid of the previous frame, for GPU culling (`Renderer.setOcclusionPyramid`) */
    const getOcclusionPyramid = () => hiZ.gpuPyramid;
    const pickOptions = {
      pickPadding: p.pickPadding,
      maxAsyncReadLag: DefaultPickOptions.maxAsyncReadLag,
      getFrame: () => frame,
    };
    /** the parts bound to the graphics context, made again by a context change (`setContext`) */
    let { hiZ, renderer, shaderManager, pickHelper, rayHelper, history } = createCanvas3DContextParts({
      graphics,
      passes,
      canvas,
      scene,
      helper,
      effects,
      hiZProps: p.hiZ,
      rendererProps: p.renderer,
      pickOptions,
      viewport: { x, y, width, height },
      getOcclusionPyramid,
    });
    // the pass's props are the props (`setProps` updates them), not a copy that goes stale
    p.hiZ = hiZ.props;
    shaderManager.updateRequired(p);
    const interactionHelper = new Canvas3dInteractionHelper(
      identify,
      asyncIdentify,
      (pickingId) => marks.getLoci(pickingId),
      input,
      camera,
      controls,
      p.interaction,
      pickHelper.synchronous,
    );
    // the corner axes at full alpha while hovered (`CameraAxes.setHovered`)
    const axesHoverSub = interactionHelper.events.hover.subscribe(({ current }) => {
      const over = isCameraAxesLoci(current.loci) && current.loci.data === helper.axes;
      if (!helper.axes.setHovered(over)) return;
      // opaque now, or transparent again: the scene's passes follow (`opacityAverage`, `hasOpaque`)
      for (const s of helper.screen.scenes) s.updateChanged(true);
      requestDraw();
    });
    // the viewport of the renderer, picking and Hi-Z from the start, not only after a resize (a headless canvas may
    // never have one)
    syncViewport();

    passes.draw.postprocessing.background.update(camera, p.postprocessing.background, (changed) => {
      if (changed) requestDraw();
    });

    let resizeRequested = false;

    //

    function getNonXRProps() {
      return {
        transparency: ctx.props.transparency,
        transparentBackground: p.transparentBackground,
        hiZ: hiZ.props.enabled,
        postprocessing: p.postprocessing.enabled,
      };
    }
    const nonXRProps = getNonXRProps();

    function saveNonXRProps() {
      Object.assign(nonXRProps, getNonXRProps());
    }

    function loadNonXRProps() {
      p.postprocessing.enabled = nonXRProps.postprocessing;
      p.transparentBackground = nonXRProps.transparentBackground;
      ctx.setProps({ transparency: nonXRProps.transparency });
      hiZ.setProps({ enabled: nonXRProps.hiZ });
    }

    function setXRProps() {
      p.postprocessing.enabled = !xrManager.props.disablePostprocessing;
      ctx.setProps({ transparency: 'blended' });
      hiZ.setProps({ enabled: false });
      // the screen layer (the corner axes) is off in XR: no screen to anchor to (`ScreenHelper.isEnabled`)

      if (xrManager.session?.environmentBlendMode === 'alpha-blend') {
        p.transparentBackground = xrPassthrough;
      }
    }

    const xrManager = new XRManager(
      graphics,
      input,
      scene,
      camera,
      stereoCamera,
      helper.pointer,
      interactionHelper,
      p.xr,
      a.xr,
    );

    const xr = {
      request: async () => {
        try {
          await xrManager.request();
        } catch (e) {
          console.error(e);
          xr.requestFailed.next(e);
        }
      },
      end: () => xrManager.end(),
      isSupported: new BehaviorSubject(false),
      isPresenting: new BehaviorSubject(false),
      requestFailed: new Subject<string>(),
    };

    let xrPassthrough = false;

    const xrSubs = [
      xrManager.isSupported.subscribe((e) => xr.isSupported.next(e)),
      xrManager.togglePassthrough.subscribe(() => {
        if (xrManager.session?.environmentBlendMode === 'alpha-blend') {
          xrPassthrough = !p.transparentBackground;
        }
      }),
      xrManager.sessionChanged.subscribe(() => {
        resizeRequested = true;
        if (xrManager.session) {
          saveNonXRProps();
          xrPassthrough = xrManager.session?.environmentBlendMode === 'alpha-blend';
          setXRProps();
        } else {
          loadNonXRProps();
        }
        resume();
        busy();
        xr.isPresenting.next(!!xrManager.session);
      }),
    ];

    //

    let notifyDidDraw = true;

    function render(force: boolean, xrFrame?: XRFrame, plan?: ViewPlan) {
      if (graphics.isContextLost) return false;
      if (graphics.xr.session && !xrFrame) return false;

      let resized = false;
      if (resizeRequested) {
        handleResize(false);
        resizeRequested = false;
        resized = true;
      }

      const drs = graphics.getDrawingBufferSize();
      if (x > drs.width || x + width < 0 || y > drs.height || y + height < 0) return false;

      if (xrFrame) {
        setXRProps();
        p.transparentBackground = xrPassthrough;
      }

      const markingUpdated = marks.resolve() && (renderer.props.colorMarker || p.marking.enabled);
      // the frame's draw of them requested by what changed them (a read back settled: `requestDraw`), not forced here:
      // a mark's values are drawn by its marking alone
      applyChangedValues();

      controls.update(currentTime);
      const cameraChanged = camera.update();
      // the scale line at the camera, before the frame's passes (a few operations when unchanged)
      helper.scaleLine.update(camera, graphics.pixelRatio);
      helper.stats.update(now());
      const xrChanged = xrManager.update(xrFrame);
      if (!xrChanged && xrFrame) return false;

      const activeAnimation = renderer.props.enableAnimation && scene.hasAnimation;
      const shouldRender = force || cameraChanged || resized || forceNextRender || xrChanged || activeAnimation;
      forceNextRender = false;
      const outputOnly = outputFrameRequested && !shouldRender;
      outputFrameRequested = false;

      // only a new frameId when something that can affect culling actually changed, so idle
      // ticks (e.g. temporal multi-sample accumulation on a resting camera) reuse the last cull
      if (shouldRender) {
        frame = createFrame();
        if (isDebugMode) console.log('New frame');
      }

      const didRender = renderFrame(shouldRender, cameraChanged, xrChanged, xrFrame, markingUpdated, plan, outputOnly);

      // a frame without the overlay: its next pick tests no depths of an earlier view
      if (didRender && !helper.overlay.isEnabled) helper.overlay.clearOccluder();

      if (didRender && retiredPasses) {
        retiredPasses.dispose();
        retiredPasses = undefined;
      }
      return didRender;
    }

    let forceDrawAfterAllCommited = false;
    let drawPaused = false;
    let isContextLost = false;
    /** set by `dispose`: idle callbacks queued before (warm-up, target release) do nothing */
    let canvasDisposed = false;

    const parts: Canvas3DParts = {
      get graphics() {
        return graphics;
      },
      get renderer() {
        return renderer;
      },
      get passes() {
        return passes;
      },
      get hiZ() {
        return hiZ;
      },
      get multiSampleHelper() {
        return getMultiSampleHelper();
      },
      get history() {
        return history;
      },
      effects,
      get pickHelper() {
        return pickHelper;
      },
      get shaderManager() {
        return shaderManager;
      },
      scene,
      helper,
      camera,
      stereoCamera,
      get frame() {
        return frame;
      },
      get output() {
        return output;
      },
      props: p,
      attribs: a,
      get disposed() {
        return canvasDisposed;
      },
      get contextLost() {
        return isContextLost || graphics.isContextLost;
      },
    };
    // the recorder made below, read when a prepare plans
    const preparer = createCanvas3DPreparer(parts, () => precompileRecorder.getList());
    /** the pointer over the canvas, for the effects reading it (`EffectView.pointer`) */
    const pointer = createEffectPointer();
    const renderFrame = createCanvas3DFrameRender({
      parts,
      getOcclusionPyramid,
      isActivelyInteracting: () => isActivelyInteracting,
      isControlsAnimating: () => controls.isAnimating,
      isMarkingHelperUpdated: () => marks.helperUpdated,
      requestFrame: () => {
        forceNextRender = true;
      },
      requestOutputFrame: () => {
        outputFrameRequested = true;
        busy();
      },
      didDrawFrame: (drawn) => {
        products = drawn;
        if (announcedProducts.sameResources(drawn)) return;
        announcedProducts.copyFrom(drawn);
        productsChanged.next(drawn);
      },
      events: frameEvents,
      time: () => currentTime,
      pointer,
    });
    const cameraReset = createCanvas3DCameraReset({
      parts,
      controls,
      isXRPresenting: () => xr.isPresenting.value,
      resetXRScale: () => xrManager.resetScale(),
      getSceneRadius,
    });

    /** prepares of new props, and holds (`holdFrames`), that frames wait for, see `holdFramesUntilPrepared` */
    let propsPreparing = 0;
    /** frames held after a commit while what it added compiles (`holdFramesWhileCompiling`) */
    let commitHolding = 0;
    /**
     * Frames with the current props wait until what they draw with is ready, when that is not the case yet (e.g.
     * WebGPU pipelines of illumination compiling, whose draws would be skipped): the last frame stays shown meanwhile,
     * instead of frames missing those draws (e.g. only the background); for at most `MaxFrameHoldMs`, so that work
     * that does not settle doesn't freeze the canvas
     */
    function holdFrames(until: Promise<unknown>, maxMs = MaxFrameHoldMs, commit = false) {
      if (commit) commitHolding += 1;
      else propsPreparing += 1;
      let held = true;
      const release = () => {
        if (!held) return;
        held = false;
        clearTimeout(limit);
        if (commit) commitHolding -= 1;
        else propsPreparing -= 1;
        requestDraw();
      };
      const limit = setTimeout(release, maxMs);
      until.then(release, release);
    }

    /** whether the last frame drew the overlay (`OverlayHelper.isEnabled`) */
    let overlayDrawn = false;
    /** whether the frames with and without the overlay were prepared (`prepare`) since the last commit */
    let overlayPrepared = false;
    /**
     * The overlay drawn from the next frame on, or no more: other passes and targets, also of the scene. Nothing else asks
     * for them where a state alone changed, so the frames wait for what was not prepared yet instead of skipping it
     */
    function syncOverlayDrawn() {
      const drawn = helper.overlay.isEnabled;
      if (drawn === overlayDrawn) return;
      overlayDrawn = drawn;
      if (!overlayPrepared) holdFramesUntilPrepared();
    }

    /**
     * `inFlight`: also while work started before is pending, which may be what the frames need (an update whose
     * pipelines `prepareObjects` requested while it built)
     */
    function holdFramesUntilPrepared(inFlight = false) {
      if (isContextLost || graphics.isContextLost) return;
      // the frames wait for their own pipelines only: those of hovering (pick, marking) with the new props compiled in
      // idle time, before a hover would skip their draws
      preparer.scheduleWarmUp();
      const { pending } = graphics.resources;
      const trackedCount = pending.trackedCount;
      preparer.prepare();
      overlayPrepared = true;
      if (pending.trackedCount === trackedCount && !(inFlight && !pending.isReady())) return;
      // the work pending once prepared (what the props need, requested by the prepare), not what is tracked after:
      // waiting until nothing is pending (`whenReady`) never settled while a trajectory played (each frame's reads),
      // and every frame held to `MaxFrameHoldMs` while the hold was renewed by each commit (`commitScene`)
      const ready = pending.whenSettled();
      propsPreparing += 1;
      let held = true;
      const release = () => {
        if (!held) return;
        held = false;
        clearTimeout(limit);
        propsPreparing -= 1;
        requestDraw();
      };
      // cleared once ready, so it only outlives the hold when the work never settles
      const limit = setTimeout(release, MaxFrameHoldMs);
      ready.then(release);
    }

    /**
     * Frames wait while work already requested is pending, for at most `MaxCommitHoldMs`: after a commit, the pipelines
     * `prepareObjects` requested while the added objects built, so that they appear whole rather than in parts. Nothing
     * is planned or requested here: a prepare before the first frame would plan objects as they are before it (splats
     * before their first sort on the GPU) and compile what no frame draws
     */
    function holdFramesWhileCompiling() {
      if (isContextLost || graphics.isContextLost) return;
      const { pending } = graphics.resources;
      if (pending.isReady()) return;
      // the work requested so far (what the commit added), not what starts meanwhile; counted apart from the props'
      // holds, so that the next commit does not take this one for a props hold (and prepare the whole scene)
      holdFrames(pending.whenSettled(), MaxCommitHoldMs, true);
    }

    function draw(options?: { force?: boolean; isSynchronous?: boolean; xrFrame?: XRFrame; plan?: ViewPlan }) {
      if (drawPaused || isContextLost) return false;
      syncOverlayDrawn();
      if (propsPreparing > 0 || commitHolding > 0 || !shaderManager.finalizeRequired(options?.isSynchronous)) {
        forceNextRender = true;
        return false;
      }
      // a frame's time on the CPU for the stats display: read only where it is on
      const frameStart = helper.stats.isEnabled ? now() : 0;
      if (render(!!options?.force, options?.xrFrame, options?.plan)) {
        if (helper.stats.isEnabled) helper.stats.frame(frameStart, now() - frameStart);
        drewInTick = true;
        lastPlanned = !!options?.plan;
        if (notifyDidDraw) didDraw.next((now() - startTime) as now.Timestamp);
        return true;
      }
      return false;
    }

    /** a frame of the canvas drawn where due, and the interaction's picks (`Canvas3D.renderView`) */
    function renderView(options?: { force?: boolean; isSynchronous?: boolean; xrFrame?: XRFrame; plan?: ViewPlan }) {
      if (isContextLost) return false;
      const drawn = draw(options);
      if (!camera.transition.inTransition && !graphics.isContextLost) {
        interactionHelper.tick(currentTime);
      }
      // a host's frame after a `manualDraw` tick found it idle: work it gave the next tick (a forced frame restarting an
      // accumulation) wakes the loop
      if (idle && wantsFrames()) busy();
      return drawn;
    }

    /** whether a tick would draw: requested, changes pending, moving, accumulating (`Canvas3D.wantsFrames`) */
    function wantsDraw() {
      if (forceNextRender || forceDrawAfterAllCommited || cameraReset.requested || resizeRequested) return true;
      if (outputFrameRequested) return true;
      if (marks.pending || scene.needsCommit) return true;
      if (camera.transition.inTransition || controls.isAnimating || controls.isMoving || isActivelyInteracting) {
        return true;
      }
      if (graphics.xr.session) return true;
      if (renderer.props.enableAnimation && scene.hasAnimation) return true;
      // a host's frame (`renderView`'s `plan`) accumulates nothing: no iterations or samples left to draw after one
      if (!lastPlanned && isAccumulating()) return true;
      // the marking pass's samples this view's only where it drew last (`Passes.claim`: another view's left are finished
      // when this one draws)
      return passes.lastView === history && passes.draw.marking.needsMoreSamples;
    }

    /** the samples' order of the canvas, made for the context's multi-sampling pass (none where its set has none) */
    let multiSampleHelper: MultiSampleHelper | undefined;
    let multiSampleHelperPass: MultiSamplePass | undefined;
    function getMultiSampleHelper() {
      const pass = passes.multiSample;
      if (pass !== multiSampleHelperPass) {
        multiSampleHelperPass = pass;
        multiSampleHelper = pass?.createHelper();
      }
      return multiSampleHelper;
    }

    /** whether the next default frame adds to the image: illumination's iterations or temporal samples left */
    function isAccumulating() {
      const { illumination } = passes;
      if (!illumination?.supported || !p.illumination.enabled) return isTemporalAccumulating();
      if (!illumination.shouldRender(p.illumination, history)) return false;
      // past the first iteration the frame draws only with a scene, or with no wait after interacting (`renderFrame`)
      return scene.count > 0 || illumination.getIteration(history) === 0 || p.userInteractionReleaseMs === 0;
    }

    function isTemporalAccumulating() {
      const helper = getMultiSampleHelper();
      return p.multiSample.mode === 'temporal' && !!helper && helper.nextSample !== -2;
    }

    function wantsFrames() {
      if (isContextLost || graphics.isContextLost) return false;
      return wantsDraw() || propsPreparing > 0 || commitHolding > 0 || hiZ.isPending || interactionHelper.isPending;
    }

    function getAccumulation() {
      const { illumination } = passes;
      if (illumination?.supported && p.illumination.enabled) {
        // converged: none accumulates (as temporal multi-sampling's samples all in)
        if (!illumination.shouldRender(p.illumination, history)) return undefined;
        const total = illumination.getMaxIterations(p.illumination);
        return { done: Math.min(illumination.getIteration(history), total), total };
      }
      if (!isTemporalAccumulating()) return undefined;
      const total = getJitterOffsets(p.multiSample.sampleLevel).length;
      return { done: Math.max(0, getMultiSampleHelper()!.nextSample), total };
    }

    /** the points' pick data, one pick for all (`queryIds`, `queryDepth`) */
    function queryPoints(points: readonly Vec2[]): Promise<readonly (PickQueryHit | undefined)[]> {
      const none = () => points.map(() => undefined);
      if (graphics.isContextLost || points.length === 0) return Promise.resolve(none());
      shaderManager.finalize(['pick'], true);
      const cam = p.camera.stereo.name === 'on' ? stereoCamera : camera;
      const poll = pickHelper.query(points, cam, frame);
      return new Promise((resolve) => {
        const check = () => {
          // the context lost meanwhile (and not restored, which disposes the helper and ends the poll): no read comes
          if (isContextLost || graphics.isContextLost) return resolve(none());
          const result = poll();
          if (result !== 'pending') return resolve(result ?? none());
          if (typeof requestAnimationFrame !== 'undefined') requestAnimationFrame(check);
          else setTimeout(check, 16);
        };
        check();
      });
    }

    function requestDraw() {
      forceNextRender = true;
      busy();
    }

    let animationFrameHandle = 0;

    function tick(
      t: now.Timestamp,
      options?: { isSynchronous?: boolean; manualDraw?: boolean; updateControls?: boolean; xrFrame?: XRFrame },
    ) {
      if (isContextLost) return;
      if (graphics.xr.session && !options?.xrFrame) return;

      drewInTick = false;
      idle = false;
      currentTime = t;
      renderer.setTime((currentTime - startTime) / 1000);
      // under `manualDraw` the caller draws: a changed scene's frame too
      commit(options?.isSynchronous, options?.manualDraw);

      // update the controler before the camera transition
      if (options?.updateControls) {
        controls.update(currentTime);
      }

      camera.transition.tick(currentTime);
      hiZ.tick();
      // the last frame culled against older levels, these of its view arrived: drawn again (`HiZPass.noteCulled`)
      if (hiZ.takeCatchUp()) forceNextRender = true;

      // the caller draws (`renderView`): idle where nothing would be drawn or completed
      if (!options?.manualDraw) renderView({ isSynchronous: options?.isSynchronous, xrFrame: options?.xrFrame });
      idle = !drewInTick && !wantsFrames();
    }

    let animationFrameCB: FrameRequestCallback | XRFrameRequestCallback | undefined = undefined;

    function _requestAnimationFrame(callback: FrameRequestCallback | XRFrameRequestCallback): number {
      animationFrameCB = callback;
      return graphics.xr.session
        ? graphics.xr.session.requestAnimationFrame(callback)
        : requestAnimationFrame(callback as FrameRequestCallback);
    }

    function _cancelAnimationFrame(handle: number): void {
      animationFrameCB = undefined;
      graphics.xr.session ? graphics.xr.session.cancelAnimationFrame(handle) : cancelAnimationFrame(handle);
    }

    function _animate(_timestamp: number, xrFrame?: XRFrame) {
      tick(now(), { xrFrame });
      animationFrameHandle = _requestAnimationFrame(_animate);
    }

    function resetTime(t: now.Timestamp) {
      startTime = t;
      controls.start(t);
      interactionHelper.resetTime(t);
    }

    function animate() {
      drawPaused = false;
      const t = now();
      controls.start(t);
      interactionHelper.resetTime(t);
      if (animationFrameHandle === 0) _animate(0);
    }

    function pause(noDraw = false) {
      drawPaused = noDraw;
      if (animationFrameHandle !== 0) {
        _cancelAnimationFrame(animationFrameHandle);
        animationFrameHandle = 0;
      }
    }

    function resume() {
      drawPaused = false;
      if (animationFrameCB) _requestAnimationFrame(animationFrameCB);
    }

    function identify(target: Vec2 | Ray3D): PickResult {
      if (graphics.isContextLost) return undefined;
      shaderManager.finalize(['pick'], true);

      if ('origin' in target) {
        return rayHelper.identify(target, camera);
      } else {
        const cam = p.camera.stereo.name === 'on' ? stereoCamera : camera;
        return pickHelper.identify(target[0], target[1], cam, frame);
      }
    }

    function asyncIdentify(target: Vec2 | Ray3D): AsyncPickData | undefined {
      if (graphics.isContextLost) return undefined;
      shaderManager.finalize(['pick'], true);

      if ('origin' in target) {
        return rayHelper.asyncIdentify(target, camera);
      } else {
        const cam = p.camera.stereo.name === 'on' ? stereoCamera : camera;
        return pickHelper.asyncIdentify(target[0], target[1], cam, frame);
      }
    }

    const precompileRecorder = new PrecompileRecorder();

    /** `deferDraw`: the frame of a changed scene left to the caller's `renderView` (`tick` with `manualDraw`) */
    function commit(isSynchronous: boolean = false, deferDraw = false) {
      const allCommited = commitScene(isSynchronous);
      shaderManager.updateRequired(p);
      // Only reset the camera after the full scene has been commited.
      if (allCommited) {
        cameraReset.resolve();
        if (forceDrawAfterAllCommited) {
          if (helper.debug.isEnabled) helper.debug.update();
          if (deferDraw) forceNextRender = true;
          else draw({ force: true });
          forceDrawAfterAllCommited = false;
        }
        commited.next(now());
      }
    }

    /**
     * Merged objects' member cells changed outside an update of their objects, applied (`Scene.updateChangedMembers`):
     * e.g. an arena surface's count read back, or its triangles extracted again into another range, before a frame or
     * an image draws them; whether any were
     */
    function applyChangedValues() {
      return scene.updateChangedMembers(true);
    }

    const sceneCommitTimeoutMs = 250;
    /**
     * what the next commit takes is what representations changed alone (`Canvas3DRepresentationsHost.objectsChanged`:
     * geometry made as a view wants it, drawn once it is ready, another level of detail in its place till then): no
     * frame held for it
     */
    let commitAlone = false;
    function commitScene(isSynchronous: boolean) {
      const sceneChanged = scene.needsCommit;
      if (!commitMainScene(isSynchronous)) return false;
      const alone = commitAlone;
      commitAlone = false;
      // after the scene: a representation moved between the layers is removed from the scene (its renderable disposed,
      // with resources it may share with the new one) before the overlay creates its renderable
      const overlayCommitted = helper.overlay.scene.needsCommit;
      const overlayChanged = commitOverlay();
      if (sceneChanged || overlayChanged) {
        overlayPrepared = false;
        // what a commit adds is waited for as it compiles (below), an object of the overlay as one of the scene; one
        // shown by its state beside a commit of the scene alone is not added by it (`syncOverlayDrawn`)
        if (overlayCommitted) overlayDrawn = helper.overlay.isEnabled;
        preparer.releasePreparedObjects();
        // frames held for the props (`holdFramesUntilPrepared`) wait for the new scene too: the hold's prepare had the
        // previous one, so the first frame after it would compile (and skip) the draws of what was added meanwhile;
        // after the overlay, whose objects change the passes' targets (e.g. DOF's). Otherwise briefly while what was
        // added compiles (`holdFramesWhileCompiling`)
        // A commit that switches the colour targets' type (the first emitter: half-float) holds for a prepare of the whole
        // scene too: the objects drawn so far have no pipelines for the targets of the new type
        if (propsPreparing > 0 || colorTypeChanges()) holdFramesUntilPrepared();
        else if (!alone) holdFramesWhileCompiling();
      }
      return true;
    }

    /** Whether the next frame draws into colour targets of another type than the last (`DrawPass.colorTypeFor`) */
    function colorTypeChanges() {
      const { colorSpace } = renderer.props;
      const next = passes.draw.colorTypeFor(p.postprocessing, scene, colorSpace);
      const { illumination } = passes;
      const traced = illumination?.supported && p.illumination.enabled;
      return next !== (traced ? illumination.colorType : passes.draw.colorType);
    }

    /** The overlay and screen layers: few objects, out of the scene's bounds, committed at once without its camera reset */
    function commitOverlay() {
      // every tick: no arrays made
      let changed = commitLayerScene(helper.overlay.scene);
      // the frames with and without it, before a state shows or hides it
      if (changed) preparer.scheduleWarmUp();
      const screens = helper.screen.scenes;
      for (let i = 0, il = screens.length; i < il; ++i) changed = commitLayerScene(screens[i]) || changed;
      return changed;
    }

    function commitLayerScene(layerScene: Scene) {
      if (!layerScene.needsCommit) return false;
      layerScene.commit();
      precompileRecorder.record(layerScene.renderables);
      return true;
    }

    function commitMainScene(isSynchronous: boolean) {
      if (!scene.needsCommit) return true;

      // the bounds of the visible objects before, which a camera reset compares with
      cameraReset.beforeCommit();

      // clear hi-Z buffer when scene changes
      hiZ.clear();

      if (!scene.commit(isSynchronous ? void 0 : sceneCommitTimeoutMs)) {
        commitQueueSize.next(scene.commitQueueSize);
        return false;
      }
      commitQueueSize.next(0);
      precompileRecorder.record(scene.renderables);
      preparer.scheduleWarmUp();

      if (helper.debug.isEnabled) helper.debug.update();
      cameraReset.afterCommit(reprCount.value === 0);

      if (!p.camera.manualReset && scene.boundingSphere.radius > 0) {
        camera.setState({ radiusMax: getSceneRadius() }, 0);
      }
      reprCount.next(reprs.getSceneCount());
      if (isDebugMode) consoleStats();

      return true;
    }

    const consoleStats = () => logCanvas3DStats(parts);

    const reprs = createCanvas3DRepresentations({
      parts,
      precompileRecorder,
      busy,
      holdFramesUntilPrepared,
      markPreparedObjectsAdded: preparer.markPreparedObjectsAdded,
      objectsChanged: (alone) => {
        if (!alone) commitAlone = false;
        else if (!scene.needsCommit) commitAlone = true;
      },
      changed: () => {
        forceDrawAfterAllCommited = true;
      },
      logStats: () => {
        if (isDebugMode) consoleStats();
      },
    });
    const marks = createCanvas3DMarks({ parts, reprs, busy, marked: () => interactionEvent.next() });

    function getProps(): Canvas3DProps {
      const radius =
        scene.boundingSphere.radius > 0
          ? 100 - Math.round((camera.transition.target.radius / getSceneRadius()) * 100)
          : 0;

      return {
        camera: {
          mode: camera.state.mode,
          helper: { ...helper.axes.props, scale: helper.scaleLine.props },
          stereo: { ...p.camera.stereo },
          fov: Math.round(radToDeg(camera.state.fov)),
          manualReset: !!p.camera.manualReset,
        },
        cameraFog:
          camera.state.fog > 0
            ? { name: 'on' as const, params: { intensity: camera.state.fog } }
            : { name: 'off' as const, params: {} },
        cameraClipping: {
          near: camera.state.clipNear,
          far: camera.state.clipFar,
          radius,
          minNear: camera.state.minNear,
        },
        cameraResetDurationMs: p.cameraResetDurationMs,
        cameraResetEasing: p.cameraResetEasing,
        cameraResetTrajectory: p.cameraResetTrajectory,
        sceneRadiusFactor: p.sceneRadiusFactor,
        transparentBackground: p.transparentBackground,
        checkeredTransparentBackground: p.checkeredTransparentBackground,
        dpoitIterations: p.dpoitIterations,
        volumeResolutionScale: p.volumeResolutionScale,
        pickPadding: p.pickPadding,
        userInteractionReleaseMs: p.userInteractionReleaseMs,
        viewport: p.viewport,

        postprocessing: { ...p.postprocessing, ...keptEffects },
        marking: { ...p.marking },
        clipGhost: p.clipGhost,
        multiSample: { ...p.multiSample },
        illumination: { ...p.illumination },
        hiZ: { ...hiZ.props },
        renderer: { ...renderer.props },
        trackball: { ...controls.props },
        interaction: { ...interactionHelper.props },

        pointer: { ...helper.pointer.props },
        stats: helper.stats.props,
        xr: { ...xrManager.props },
      };
    }

    const contextLostSub = contextLost?.subscribe(() => {
      isContextLost = true;
      pickHelper.dirty = true;
    });

    const resized = new BehaviorSubject<any>(0);

    function handleResize(draw = true) {
      busy();
      passes.updateSize();
      updateViewport();
      syncViewport();
      if (draw) requestDraw();
      resized.next(+new Date());
    }

    addConsoleStatsProvider(consoleStats);

    const effectsChangedSub = effects.changed.subscribe(() => {
      busy();
      limitToSupported(p);
      shaderManager.updateRequired(p);
      holdFramesUntilPrepared();
      preparer.scheduleTargetRelease();
      requestDraw();
    });

    // a point drawn or no longer (e.g. the image offscreen for `afterChain`): frames wait for the plan's pipelines
    const layersChangedSub = helper.layers.changed.subscribe(() => {
      holdFramesUntilPrepared();
      preparer.scheduleTargetRelease();
      requestDraw();
    });

    const ctxChangedSub = ctx.changed?.subscribe(() => {
      scene.setTransparency(passes.draw.transparency);
      // e.g. the pipelines of another transparency mode: frames wait for them as for a props change
      holdFramesUntilPrepared();
      // e.g. the targets of the transparency mode no longer drawn
      preparer.scheduleTargetRelease();
      requestDraw();
    });

    // e.g. images loaded into textures: drawn with placeholders until then
    const onPendingSettled = () => requestDraw();
    const outOfMemory = new Subject<string>();
    const representationFailed = new Subject<Canvas3D.RepresentationFailure>();
    const subscribeContext = () => [
      graphics.resources.pending.settled.subscribe(onPendingSettled),
      graphics.resources.outOfMemory.subscribe((message) => outOfMemory.next(message)),
    ];
    let contextSubs = subscribeContext();

    const contextChanged = new Subject<Canvas3D.ContextChange>();
    const imagePasses = new Set<WeakRef<ImagePass>>();

    /**
     * Rebuilds what is bound to the graphics context on the context of `ctx` (after `ctx.setBackend`): the renderer,
     * passes and helpers are created again with their props; the scene and helpers keep their render objects except
     * those holding resources of the previous context, which their owners create again (see `contextChanged`)
     */
    function setContext(change: Canvas3DContext.ContextChange) {
      const { renderer: rendererProps, hiZ: hiZProps } = getProps();
      preparer.destroyItems();
      disposeCanvas3DContextParts({ hiZ, renderer, shaderManager, pickHelper, rayHelper, history });
      for (const s of contextSubs) s.unsubscribe();

      graphics = ctx.graphics;
      // the passes replaced: their background's assets released once the new ones drew (their textures went with the
      // old context)
      if (passes !== ctx.passes) {
        retiredPasses?.dispose();
        retiredPasses = passes;
      }
      passes = ctx.passes;
      canvas = ctx.canvas;
      // of the previous context's passes
      products = undefined;
      // a target of the previous context (`setOutput`): frames go to the drawing buffer until the host sets one again
      output = 'drawing-buffer';

      // the corner axes are made again below, not by a representation
      const axesObjects = new Set(helper.axes.renderObjects);
      const dropped = [
        ...scene.setContext(graphics),
        ...helper.overlay.setContext(graphics),
        ...helper.screen.setContext(graphics).filter((o) => !axesObjects.has(o)),
      ];
      for (const o of dropped) reprs.drop(o);
      helper.debug.setContext(graphics);
      helper.axes.setProps(helper.axes.props);

      helper.pointer.setContext(graphics);
      helper.stats.setContext(graphics);
      xrManager.setContext(graphics);
      supportedPropsLimiter = createSupportedPropsLimiter(graphics);
      limitToSupported(p);
      // linear colour where the new context has half-float targets only (a fallback to one without: display)
      const limitedRenderer = limitColorSpace(rendererProps);
      p.renderer = limitColorSpace(p.renderer);
      if (limitedRenderer !== rendererProps) scene.setGlobals({ ...scene.globals, dLinearColor: false });

      ({ hiZ, renderer, shaderManager, pickHelper, rayHelper, history } = createCanvas3DContextParts({
        graphics,
        passes,
        canvas,
        scene,
        helper,
        effects,
        hiZProps,
        rendererProps: limitedRenderer,
        pickOptions: { ...pickOptions, pickPadding: p.pickPadding },
        viewport: { x, y, width, height },
        getOcclusionPyramid,
      }));
      p.hiZ = hiZ.props;
      syncViewport();
      interactionHelper.resetPicks(pickHelper.synchronous);
      passes.draw.postprocessing.background.update(camera, p.postprocessing.background, (changed) => {
        if (changed) requestDraw();
      });
      scene.setTransparency(passes.draw.transparency);
      contextSubs = subscribeContext();

      isContextLost = false;
      syncCanvasBackground(canvas, p);
      handleResize(false);
      shaderManager.updateRequired(p);
      forceDrawAfterAllCommited = true;
      requestDraw();

      for (const ref of [...imagePasses]) {
        const pass = ref.deref();
        if (pass) pass.setContext(graphics, renderer, helper);
        else imagePasses.delete(ref);
      }

      // representations continue with the new context and update: visuals create again what was rendered or computed
      // with the previous context and geometry relying on what the new one lacks (see `GeometryUtils.isCompatible`),
      // the others change nothing
      // pending work (`resources.pending`) till each is done: an image waits for what they draw (`ImagePass`)
      for (const repr of reprs.keys()) {
        repr.setGraphics?.(graphics);
        const updating = repr
          .createOrUpdate()
          .run()
          .then(() => {
            if (reprs.has(repr)) reprs.add(repr);
          })
          .catch((e) => {
            console.error('Updating a representation for the new graphics context failed', e);
            representationFailed.next({ repr, error: e, reason: 'context' });
          });
        graphics.resources.pending.track(updating, 'representation update for the new context');
      }

      const unowned = dropped.filter((o) => reprs.isDropped(o) && !reprs.owns(o));
      contextChanged.next({ dropped: unowned, reason: change.reason });
    }

    const ctxContextChangedSub = ctx.contextChanged?.subscribe(setContext);

    /** a move of the pointer: the frame the effects reading it ask for (`readsPointer`) */
    function pointerMoved() {
      // in the chain's order, the helpers' overlay as drawn: it decides which effects run per sample
      const screen = effects.screenFor(p.postprocessing.priority);
      const reads = readsPointer(screen, p.postprocessing, scene, OverlayPass.isEnabled(helper));
      if (reads === 'frame') {
        requestDraw();
      } else if (reads === 'output') {
        outputFrameRequested = true;
        busy();
      }
    }

    // Monitor user interactions
    let isDragging = false;
    let isActivelyInteracting = false;
    const interactionSubs = [
      input.drag.subscribe(() => {
        isDragging = true;
      }),
      input.interactionEnd.subscribe(() => {
        isDragging = false;
      }),
      merge(input.drag, input.pinch, input.wheel, input.interactionEnd).subscribe(() => {
        interactionEvent.next();
      }),
      interactionEvent.subscribe(() => {
        isActivelyInteracting = true;
      }),
      interactionEvent.pipe(debounceTime(p.userInteractionReleaseMs)).subscribe(() => {
        // no requestDraw here: it would force a full illumination restart (flash) even
        // though the next animation frame already resumes accumulation on its own
        isActivelyInteracting = isDragging;
        busy();
      }),
      // any input may give the next tick work (controls, hover, picking): an idle loop asks for frames again
      merge(
        input.move,
        input.drag,
        input.interactionEnd,
        input.wheel,
        input.pinch,
        input.gesture,
        input.click,
        input.leave,
        input.enter,
        input.resize,
        input.modifiers,
        input.key,
        input.keyDown,
        input.keyUp,
        input.lock,
        input.trackedPointers,
      ).subscribe(busy),
      camera.stateChanged.subscribe(busy),
      // the pointer for the effects reading it: a frame again where one draws (`ScreenEffect.readsPointer`)
      input.move.subscribe((e) => {
        if (updatePointer(pointer, e.x, e.y, e.buttons, e.inside, input.pixelRatio)) pointerMoved();
      }),
      input.leave.subscribe(() => {
        if (!pointer.inside) return;
        pointer.inside = false;
        pointerMoved();
      }),
      input.interactionEnd.subscribe(() => {
        if (releasePointer(pointer)) pointerMoved();
      }),
    ];

    //

    if (isDebugMode && canvas) {
      let occlusionLoci: Loci | undefined = undefined;

      const printOcclusion = (loci: Loci | undefined) => {
        const s = loci && Loci.getBoundingSphere(Loci.normalize(loci, 'residue'));
        hiZ.debugOcclusion(s);
      };

      input.click.subscribe(async (e) => {
        if (!e.modifiers.control || e.button !== 2) return;

        const p = await asyncIdentify(Vec2.create(e.x, e.y))?.wait();
        if (!p) {
          occlusionLoci = undefined;
          printOcclusion(occlusionLoci);
          return;
        }

        const l = marks.getLoci(p.id);
        occlusionLoci = l.loci;
        printOcclusion(occlusionLoci);
      });

      didDraw.subscribe(() => {
        setTimeout(() => {
          printOcclusion(occlusionLoci);
        }, 100);
      });
    }

    //

    return {
      get graphics() {
        return graphics;
      },
      contextChanged,
      outOfMemory,
      representationFailed,

      add: reprs.add,
      remove: reprs.remove,
      commit,
      update: (repr, keepSphere) => {
        if (!reprs.update(repr, !!keepSphere)) return;
        // in a fresh scene frame's `frameStarted`, its passes draw the values: no frame forced after (canvas.md §1)
        if (keepSphere && frameEvents.startingFreshScene) return;
        forceDrawAfterAllCommited = true;
        busy();
      },
      clear: () => {
        reprs.clear();
        requestDraw();
        reprCount.next(reprs.getSceneCount());
      },
      syncVisibility: () => {
        if (camera.state.radiusMax === 0) cameraReset.requestImmediate();

        if (scene.syncVisibility()) {
          if (helper.debug.isEnabled) helper.debug.update();
        }
        helper.overlay.scene.syncVisibility();
        for (const s of helper.screen.scenes) s.syncVisibility();
        requestDraw();
      },

      requestDraw,
      prepare: preparer.prepare,
      precompile: preparer.precompile,
      prepareObjects: preparer.prepareObjects,
      getPrecompileList: () => precompileRecorder.getList(),
      resetPrecompileList: () => precompileRecorder.reset(),
      tick,
      animate,
      resetTime,
      pause,
      resume,
      holdFrames,

      requestAnimationFrame: _requestAnimationFrame,
      cancelAnimationFrame: _cancelAnimationFrame,

      identify,
      asyncIdentify,
      mark: marks.mark,
      getLoci: marks.getLoci,

      handleResize,
      requestResize: () => {
        resizeRequested = true;
        busy();
      },
      requestCameraReset: (options) => {
        cameraReset.request(options);
        busy();
      },
      camera,
      // getters: the scene computes its spheres when read (into the same objects), not where they changed
      get boundingSphere() {
        return scene.boundingSphere;
      },
      get boundingSphereVisible() {
        return scene.boundingSphereVisible;
      },
      get notifyDidDraw() {
        return notifyDidDraw;
      },
      set notifyDidDraw(v: boolean) {
        notifyDidDraw = v;
      },
      get isIdle() {
        return idle;
      },
      wake,
      get wantsFrames() {
        return wantsFrames();
      },
      get accumulation() {
        return getAccumulation();
      },
      frameStarted: frameEvents.frameStarted,
      frameDrawn: frameEvents.frameDrawn,
      renderView: (options) => renderView(options),
      queryIds: async (points) => (await queryPoints(points)).map((h) => h?.id),
      queryDepth: async (points) => (await queryPoints(points)).map((h) => h?.depth),
      didDraw,
      get products() {
        return products;
      },
      productsChanged,
      layers: helper.layers,
      commited,
      commitQueueSize,
      reprCount,
      resized,
      setProps: (properties, doNotRequestDraw = false) => {
        let props: PartialCanvas3DProps =
          typeof properties === 'function' ? produce(getProps(), properties as any) : properties;
        if (props.renderer?.colorSpace) props = { ...props, renderer: limitColorSpace(props.renderer) };
        busy();

        if (props.sceneRadiusFactor !== undefined) {
          p.sceneRadiusFactor = props.sceneRadiusFactor;
          camera.setState({ radiusMax: getSceneRadius() }, 0);
        }

        const cameraState: Partial<Camera.Snapshot> = Object.create(null);
        if (props.camera && props.camera.mode !== undefined && props.camera.mode !== camera.state.mode) {
          cameraState.mode = props.camera.mode;
        }
        const oldFov = Math.round(radToDeg(camera.state.fov));
        if (props.camera && props.camera.fov !== undefined && props.camera.fov !== oldFov) {
          cameraState.fov = degToRad(props.camera.fov);
        }
        if (props.cameraFog !== undefined && props.cameraFog.params) {
          const newFog = props.cameraFog.name === 'on' ? props.cameraFog.params.intensity : 0;
          if (newFog !== camera.state.fog) cameraState.fog = newFog;
        }
        if (props.cameraClipping !== undefined) {
          if (props.cameraClipping.near !== undefined && props.cameraClipping.near !== camera.state.clipNear) {
            cameraState.clipNear = props.cameraClipping.near;
          }
          if (props.cameraClipping.far !== undefined && props.cameraClipping.far !== camera.state.clipFar) {
            cameraState.clipFar = props.cameraClipping.far;
          }
          if (props.cameraClipping.minNear !== undefined && props.cameraClipping.minNear !== camera.state.minNear) {
            cameraState.minNear = props.cameraClipping.minNear;
          }
          if (props.cameraClipping.radius !== undefined) {
            const radius = (getSceneRadius() / 100) * (100 - props.cameraClipping.radius);
            if (radius > 0 && radius !== cameraState.radius) {
              // if radius = 0, NaNs happen
              cameraState.radius = Math.max(radius, 0.01);
            }
          }
        }
        if (Object.keys(cameraState).length > 0) camera.setState(cameraState);

        if (props.camera?.helper) {
          helper.axes.setProps(props.camera.helper);
          if (props.camera.helper.scale) {
            helper.scaleLine.setProps(props.camera.helper.scale);
            requestDraw();
          }
        }
        if (props.camera?.manualReset !== undefined) p.camera.manualReset = props.camera.manualReset;
        if (props.camera?.stereo !== undefined) {
          Object.assign(p.camera.stereo, props.camera.stereo);
          stereoCamera.setProps(p.camera.stereo.params);
          // the frame is cropped outside stereo only
          updateViewport();
          syncViewport();
        }
        if (props.cameraResetDurationMs !== undefined) p.cameraResetDurationMs = props.cameraResetDurationMs;
        if (props.cameraResetEasing !== undefined) p.cameraResetEasing = props.cameraResetEasing;
        if (props.cameraResetTrajectory !== undefined) p.cameraResetTrajectory = props.cameraResetTrajectory;
        if (props.transparentBackground !== undefined) p.transparentBackground = props.transparentBackground;
        if (props.checkeredTransparentBackground !== undefined)
          p.checkeredTransparentBackground = props.checkeredTransparentBackground;
        if (props.dpoitIterations !== undefined) p.dpoitIterations = props.dpoitIterations;
        if (props.volumeResolutionScale !== undefined) p.volumeResolutionScale = props.volumeResolutionScale;
        if (props.pickPadding !== undefined) {
          p.pickPadding = props.pickPadding;
          pickHelper.setPickPadding(p.pickPadding);
        }
        if (props.userInteractionReleaseMs !== undefined) p.userInteractionReleaseMs = props.userInteractionReleaseMs;
        if (props.viewport !== undefined) {
          const doNotUpdate =
            p.viewport === props.viewport ||
            (p.viewport.name === props.viewport.name && shallowEqual(p.viewport.params, props.viewport.params));

          if (!doNotUpdate) {
            p.viewport = props.viewport;
            updateViewport();
            syncViewport();
          }
        }

        if (props.postprocessing?.background) {
          Object.assign(p.postprocessing.background, props.postprocessing.background);
          passes.draw.postprocessing.background.update(camera, p.postprocessing.background, (changed) => {
            if (changed && !doNotRequestDraw) requestDraw();
          });
        }
        if (props.postprocessing) Object.assign(p.postprocessing, props.postprocessing);
        if (props.marking) Object.assign(p.marking, props.marking);
        if (props.clipGhost) p.clipGhost = props.clipGhost;
        if (props.illumination) Object.assign(p.illumination, props.illumination);
        if (props.multiSample) Object.assign(p.multiSample, props.multiSample);
        if (props.postprocessing || props.marking || props.multiSample) limitToSupported(p);
        if (props.hiZ) hiZ.setProps(props.hiZ);
        if (props.renderer || props.marking) {
          scene.setGlobals({
            dColorMarker: isMaterialColorMarker(
              {
                colorMarker: props.renderer?.colorMarker ?? renderer.props.colorMarker,
              },
              p.marking,
            ),
            dLightCount: Math.min(props.renderer?.light?.length ?? renderer.props.light.length, MaxLightCount),
            dLinearColor: (props.renderer?.colorSpace ?? renderer.props.colorSpace) === 'linear',
          });
        }
        if (props.renderer) {
          renderer.setProps(props.renderer);
          // the frames' props as well: the passes take them over the live renderer's (the marking pass, so that
          // preparing can give props the canvas is not set to); stale, dimming set after the canvas was created was lost
          Object.assign(p.renderer, props.renderer);
        }
        if (props.trackball) controls.setProps(props.trackball);
        if (props.interaction) interactionHelper.setProps(props.interaction);

        if (props.pointer) helper.pointer.setProps(props.pointer);
        if (props.stats) {
          helper.stats.setProps(props.stats);
          requestDraw();
        }
        if (props.xr) xrManager.setProps(props.xr);

        if (cameraState.mode === 'orthographic') {
          p.camera.stereo.name = 'off';
        }

        if (
          'transparentBackground' in props ||
          'checkeredTransparentBackground' in props ||
          (props.renderer && 'backgroundColor' in props.renderer)
        ) {
          syncCanvasBackground(canvas, p);
        }

        shaderManager.updateRequired(p);
        holdFramesUntilPrepared();
        preparer.scheduleTargetRelease();
        if (!doNotRequestDraw) {
          requestDraw();
        }
      },
      setAttribs: (attribs: PartialCanvas3DAttribs) => {
        busy();
        if (attribs.trackball) controls.setAttribs(attribs.trackball);
        if (attribs.xr) xrManager.setAttribs(attribs.xr);
        if (attribs.warmUp !== undefined) a.warmUp = attribs.warmUp;
      },
      get output() {
        return output;
      },
      setOutput: (value: 'drawing-buffer' | RenderTarget) => {
        if (value === output) return;
        output = value;
        // marking's base was presented to the last output: not redrawn into this one
        passes.draw.marking.invalidate();
        // e.g. the image offscreen for an output from outside: frames wait for the plan's pipelines
        holdFramesUntilPrepared();
        preparer.scheduleTargetRelease();
        requestDraw();
      },
      getImagePass: (props: Partial<ImageProps> = {}) => {
        const pass = new ImagePass(
          graphics,
          assetManager,
          renderer,
          scene,
          camera,
          helper,
          props,
          passes.set,
          effects,
          () => {
            const committing = scene.needsCommit || helper.overlay.scene.needsCommit;
            if (committing) commit(true);
            const changed = applyChangedValues();
            // marks no frame applied yet (a canvas without frames, headless): in the image, and in the next frame
            const marked = marks.pending && marks.resolve();
            if (marked) requestDraw();
            return committing || changed || marked;
          },
        );
        imagePasses.add(new WeakRef(pass));
        return pass;
      },
      getRenderObjects(): GraphicsRenderObject[] {
        const renderObjects: GraphicsRenderObject[] = [];
        scene.forEach((_, ro) => renderObjects.push(ro));
        return renderObjects;
      },

      get props() {
        return getProps();
      },
      get attribs() {
        return {
          trackball: controls.attribs,
          xr: xrManager.attribs,
          warmUp: a.warmUp,
        };
      },
      get input() {
        return input;
      },
      get stats() {
        return renderer.stats;
      },
      get interaction() {
        return interactionHelper.events;
      },
      debugRegistry: helper.debug,
      xr,
      effects,
      dispose: () => {
        canvasDisposed = true;
        retiredPasses?.dispose();
        retiredPasses = undefined;
        removeInstance?.();
        preparer.cancelWarmUp();
        passes.targets.cancelRelease();
        contextLostSub?.unsubscribe();
        ctxChangedSub?.unsubscribe();
        ctxContextChangedSub?.unsubscribe();
        effectsChangedSub.unsubscribe();
        layersChangedSub.unsubscribe();
        for (const s of contextSubs) s.unsubscribe();

        for (const s of xrSubs) s.unsubscribe();
        xrSubs.length = 0;

        for (const s of interactionSubs) s.unsubscribe();
        interactionSubs.length = 0;

        cancelAnimationFrame(animationFrameHandle);
        animationFrameCB = undefined;

        marks.clear();

        scene.clear();
        helper.overlay.scene.clear();
        helper.screen.clear();
        helper.debug.clear();
        preparer.destroyItems();
        controls.dispose();
        renderer.dispose();
        axesHoverSub.unsubscribe();
        interactionHelper.dispose();
        hiZ.dispose();
        pickHelper.dispose();
        rayHelper.dispose();
        // nothing of this view finished later on the context's passes (`Passes.claim`)
        passes.release(history);
        history.dispose();
        xrManager.dispose();

        reprCount.complete();
        interactionEvent.complete();
        didDraw.complete();
        frameEvents.dispose();
        productsChanged.complete();
        wake.complete();
        resized.complete();
        commited.complete();
        commitQueueSize.complete();
        xr.isPresenting.complete();
        xr.isSupported.complete();
        xr.requestFailed.complete();
        contextChanged.complete();
        outOfMemory.complete();
        representationFailed.complete();

        removeConsoleStatsProvider(consoleStats);
      },
    };

    function updateViewport() {
      const oldX = x,
        oldY = y,
        oldWidth = width,
        oldHeight = height;
      const oldFrame = Viewport.clone(viewFrame);
      const drs = graphics.getDrawingBufferSize();

      if (p.viewport.name === 'canvas') {
        Viewport.set(viewFrame, 0, 0, drs.width, drs.height);
      } else if (p.viewport.name === 'static-frame') {
        const { params } = p.viewport;
        const { pixelRatio } = graphics;
        Viewport.set(
          viewFrame,
          params.x * pixelRatio,
          params.y * pixelRatio,
          params.width * pixelRatio,
          params.height * pixelRatio,
        );
      } else if (p.viewport.name === 'relative-frame') {
        const { params } = p.viewport;
        Viewport.set(
          viewFrame,
          Math.round(params.x * drs.width),
          Math.round(params.y * drs.height),
          Math.round(params.width * drs.width),
          Math.round(params.height * drs.height),
        );
      }

      // the frame's part inside the drawing buffer is drawn, the camera projecting that part of the frame's frustum
      // (`Camera.Crop`): implementations may reject a viewport outside the target (Safari's WebGPU). Not in stereo
      // (the eyes' projections are of `camera.viewport`) or where nothing is inside: the frame as given
      const x0 = Math.max(viewFrame.x, 0);
      const y0 = Math.max(viewFrame.y, 0);
      const x1 = Math.min(viewFrame.x + viewFrame.width, drs.width);
      const y1 = Math.min(viewFrame.y + viewFrame.height, drs.height);
      const cropped =
        x1 > x0 && y1 > y0 && !Viewport.equals(Viewport.set(tmpViewport, x0, y0, x1 - x0, y1 - y0), viewFrame);
      if (cropped && p.camera.stereo.name !== 'on') {
        x = x0;
        y = y0;
        width = x1 - x0;
        height = y1 - y0;
        Camera.setCrop(viewCrop, viewFrame.width, viewFrame.height, x0 - viewFrame.x, y0 - viewFrame.y);
      } else {
        x = viewFrame.x;
        y = viewFrame.y;
        width = viewFrame.width;
        height = viewFrame.height;
        viewCrop.enabled = false;
      }

      if (
        oldX !== x ||
        oldY !== y ||
        oldWidth !== width ||
        oldHeight !== height ||
        !Viewport.equals(oldFrame, viewFrame)
      ) {
        forceNextRender = true;
      }
    }

    function syncViewport() {
      pickHelper.setViewport(x, y, width, height);
      renderer.setViewport(x, y, width, height);
      Viewport.set(camera.viewport, x, y, width, height);
      Camera.copyCrop(camera.crop, viewCrop);
      // the controls measure by the frame (`Camera.getFrame`)
      Viewport.copy(controls.viewport, viewFrame);
      hiZ.setViewport(x, y, width, height);
    }
  }
}
