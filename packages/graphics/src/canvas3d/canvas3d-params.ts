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

import { RendererParams } from '@molstar/graphics/gl/renderer';
import { EasingParamDefinition } from '@molstar/core/math/easing';
import { deepClone, isPlainObject } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { StereoCameraParams } from './camera/stereo.js';
import { TransitionTrajectoryParamDefinition } from './camera/transition-functions.js';
import { DefaultTrackballControlsAttribs, TrackballControlsParams } from './controls/trackball.js';
import { CameraHelperParams } from './helper/camera-helper.js';
import { Canvas3dInteractionHelperParams } from './helper/interaction-events.js';
import { PointerHelperParams } from './helper/pointer-helper.js';
import { StatsDisplayParams } from './helper/stats-display.js';
import { DefaultXRManagerAttribs, XRManagerParams } from './helper/xr-manager.js';
import { HiZParams } from './passes/hi-z.js';
import { ClipGhostOptionParams, IlluminationParams, MultiSampleParams } from './passes/params.js';
import { migrateCanvas3DProps } from './props-migration.js';
import { MarkingParams } from './passes/marking.js';
import type { TransparencyMode } from './passes/draw.js';
import type { CanvasEffect, EffectList } from './effects/effect-list.js';
import type { ScreenEffect } from './effects/effect.js';
import { camelCaseToWords } from '@molstar/core/util/string';
import { PostprocessingParams } from './passes/postprocessing.js';

// The params, props and attribs of a canvas (`Canvas3D`), and the params of its effects as a UI shows them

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
export const DisplayRangeOptions: [DisplayRangeSetting, string][] = [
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
 * All props of `given`: a group left out, or a part of one, is the defaults' (`Canvas3D.create`; `setProps` leaves such
 * what they were). A choice (`name`, `params`) is taken whole. The values are copies
 */
export function completeCanvas3DProps(given: PartialCanvas3DProps): Canvas3DProps {
  const props = deepClone(DefaultCanvas3DParams) as Record<string, any>;
  for (const [key, value] of Object.entries(deepClone(given) as Record<string, any>)) {
    if (value === undefined) continue;
    const isGroup = isPlainObject(value) && !('name' in value && 'params' in value) && isPlainObject(props[key]);
    if (!isGroup) props[key] = value;
    else for (const [k, v] of Object.entries(value)) if (v !== undefined) props[key][k] = v;
  }
  return props as Canvas3DProps;
}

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
 * canvas params (`PD.normalizeParams`, defaults for the missing children, unless they are to be left out: `missing`
 * 'skip'), the post-processing values of effects not in `effects` (an outside effect not listed yet) kept as given: a
 * canvas keeps them until the effect is listed (`Canvas3D.effects`)
 */
export function normalizeCanvas3DProps(
  effects: EffectList | undefined,
  props: unknown,
  missing: 'children' | 'skip' = 'children',
): Partial<Canvas3DProps> {
  props = migrateCanvas3DProps(props);
  const params = effects ? getCanvas3DParams(effects) : Canvas3DParams;
  const normalized: Partial<Canvas3DProps> = PD.normalizeParams(params, props, missing);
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
  /**
   * while the canvas is at rest, compile what the props likely next draw with (illumination, the other projection, each
   * effect, the other transparency modes), so that turning one on doesn't wait for compiling; two at a time, never what
   * a frame waits for. In browsers with `requestIdleCallback`
   */
  idlePrecompile: true,
  /**
   * a camera somebody placed (a view set, a person's own move: `Camera.placements`) stays while anything it was placed
   * over is there, whatever comes or moves; false: new content out of view resets it, as in v5
   */
  keepPlacedCamera: false,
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
