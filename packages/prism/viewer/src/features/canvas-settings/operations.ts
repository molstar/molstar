/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Developed in collaboration with Anyfold <https://anyfold.ai/>
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  Canvas3DParams,
  type Canvas3DProps,
  type DisplayRangeSetting,
  type PartialCanvas3DProps,
} from '@molstar/graphics/canvas3d/canvas3d';
import type { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { getLightMode, LightModeParam, lightModeProps } from '@molstar/graphics/canvas3d/light-mode';
import { type ApiContext, ApiResult, type ApiFailure, type OperationDefinition } from '../../api/area.js';
import { OptionalParam, SwitchParam, type SwitchValue } from '../../api/params.js';
import { checkValues } from '../../api/run.js';
import { changeWords } from '../../api/change-words.js';
import { getUnsupportedReasons } from '@molstar/graphics/canvas3d/passes/supported-props';
import type { ColorSpace } from '@molstar/graphics/gl/renderer';
import { graphicsBackendIds, outsideEffectParams, underlayEffectParams } from '../../sources/viewer-sources.js';

// The `canvas-settings` feature's operations (api.md §2, the `canvas` row; viewer-spec.md §3.1): added to the
// core's `canvas` area, as only built-in features may. The card's sections edit through `canvas.settings` (one section's
// values, as the classic simple settings map them); tools and commands take the named ones.

/** The card's sections, as the classic simple settings group Canvas3D's params. */
export const CanvasSections = {
  background: PD.Group({
    color: PD.Color(Canvas3DParams.renderer.params.backgroundColor.defaultValue, { label: 'Color' }),
    transparent: PD.Boolean(false),
    style: Canvas3DParams.postprocessing.params.background,
  }),
  lighting: PD.Group({
    light: LightModeParam,
    occlusion: Canvas3DParams.postprocessing.params.occlusion,
    shadow: Canvas3DParams.postprocessing.params.shadow,
    outline: Canvas3DParams.postprocessing.params.outline,
    glowLight: Canvas3DParams.postprocessing.params.glowLight,
    dof: { ...Canvas3DParams.postprocessing.params.dof, label: 'Depth of field' },
    fog: Canvas3DParams.cameraFog,
  }),
  camera: Canvas3DParams.camera,
  clipping: PD.Group({ ...Canvas3DParams.cameraClipping.params }),
  // WebXR's settings (Canvas3D's `xr`, the classic XRManager's params): used the next time the headset view is entered.
  xr: Canvas3DParams.xr,
  advanced: PD.Group({
    illumination: Canvas3DParams.illumination,
    multiSample: Canvas3DParams.multiSample,
    sharpening: Canvas3DParams.postprocessing.params.sharpening,
    bloom: Canvas3DParams.postprocessing.params.bloom,
    toneMapping: Canvas3DParams.postprocessing.params.toneMapping,
    colorSpace: { ...Canvas3DParams.renderer.params.colorSpace, label: 'Color space' },
    volumeResolutionScale: { ...Canvas3DParams.volumeResolutionScale, label: 'Volume resolution' },
  }),
  // The effects the canvas draws that are not built in (an extension's): no fixed params, those of the effects listed
  // (`sectionParams`, `CanvasState.outsideEffects`); the section shown where there are any
  effects: PD.Group({}),
};

export type CanvasSection = keyof typeof CanvasSections;

/** The sections' fields that are post-processing effects, by their ids (`CanvasState.effects`). */
const EffectFields: Partial<Record<CanvasSection, readonly string[]>> = {
  lighting: ['occlusion', 'shadow', 'outline', 'glowLight', 'dof'],
  advanced: ['sharpening', 'bloom', 'toneMapping'],
};

/**
 * The sections' fields that are optional passes, by their kinds (`CanvasState.passes`): not shown where the context
 * does not compose the pass (`PluginContext.canvas3dPasses`)
 */
const PassFields: Partial<Record<CanvasSection, Readonly<Record<string, string>>>> = {
  advanced: { illumination: 'illumination', multiSample: 'multiSample', volumeResolutionScale: 'volume' },
};

/** Whether `field` is one of the Background section's underlays (an extension's, not of its fixed fields) */
function isUnderlayField(section: CanvasSection, field: string) {
  return section === 'background' && !(field in CanvasSections.background.params);
}

/** The features of a section's fields the device may not draw (`CanvasState.unsupported`), by field */
function featureOf(section: CanvasSection, field: string): string | undefined {
  // the Effects section's fields are effects, by their ids, as the Background section's underlays
  if (section === 'effects' || isUnderlayField(section, field) || EffectFields[section]?.includes(field)) return field;
  const pass = PassFields[section]?.[field];
  return pass === 'volume' ? undefined : pass;
}

/** The effects as said when the viewer does not draw them ("This viewer does not draw shadows."). */
const EffectNames: Readonly<Record<string, string>> = {
  occlusion: 'ambient occlusion',
  shadow: 'shadows',
  outline: 'outlines',
  glowLight: 'the glow light',
  dof: 'depth of field',
  sharpening: 'sharpening',
  bloom: 'bloom',
  toneMapping: 'tone mapping',
  illumination: 'illumination',
  multiSample: 'multi-sampling',
  volumeResolutionScale: 'volumes at a lower resolution',
};

// Param definitions only, like the sections themselves: one cache for the page.
const sectionParamsCache = new Map<string, PD.Params>();

/**
 * A section's params with the effects the canvas does not draw hidden (`effects`: `CanvasState.effects`; undefined:
 * all shown) and the optional passes the context does not compose (`passes`: `CanvasState.passes`; undefined: all
 * shown), their values kept as they are: the same object for the same ones, so a form is made again only when they
 * change.
 */
export function canvasSectionParams(
  section: CanvasSection,
  effects: readonly string[] | undefined,
  passes?: readonly string[],
): PD.Params {
  const params = CanvasSections[section].params as PD.Params;
  const hidden = effects ? (EffectFields[section] ?? []).filter((id) => !effects.includes(id)) : [];
  if (passes) {
    for (const [field, kind] of Object.entries(PassFields[section] ?? {})) {
      if (!passes.includes(kind)) hidden.push(field);
    }
  }
  if (!hidden.length) return params;
  const key = `${section}:${hidden.join(',')}`;
  let out = sectionParamsCache.get(key);
  if (!out) {
    out = { ...params };
    for (const id of hidden) out[id] = { ...params[id], isHidden: true };
    sectionParamsCache.set(key, out);
  }
  return out;
}

const backgroundParamsCache = new WeakMap<PD.Params, PD.Params>();

/**
 * The Background section's params: its fixed ones, then the listed underlays' (`underlays`: `underlayEffectParams`, a
 * background drawn by a shader); the same object for the same underlays
 */
export function backgroundSectionParams(underlays: PD.Params): PD.Params {
  const fixed = CanvasSections.background.params as PD.Params;
  if (Object.keys(underlays).length === 0) return fixed;
  let params = backgroundParamsCache.get(underlays);
  if (!params) backgroundParamsCache.set(underlays, (params = { ...fixed, ...underlays }));
  return params;
}

/**
 * A section's params: the fixed ones, the Effects section's those of the effects listed not built in (`effects`: the
 * canvas's list, `PluginContext.canvas3dEffects`), the Background section's with the listed underlays
 */
export function sectionParams(section: CanvasSection, effects: EffectList): PD.Params {
  if (section === 'effects') return outsideEffectParams(effects);
  if (section === 'background') return backgroundSectionParams(underlayEffectParams(effects));
  return CanvasSections[section].params as PD.Params;
}

/**
 * A section's fields the device can't draw (`unsupported`: `CanvasState.unsupported`), with the reason: shown disabled
 * (`ParamsFormOptions.disabled`)
 */
export function canvasSectionDisabled(
  section: CanvasSection,
  unsupported: Readonly<Record<string, string>> | undefined,
): Record<string, string> {
  const disabled: Record<string, string> = {};
  if (!unsupported) return disabled;
  for (const field of Object.keys(CanvasSections[section].params)) {
    const feature = featureOf(section, field);
    const reason = feature && unsupported[feature];
    if (reason) disabled[field] = `${reason[0].toUpperCase()}${reason.slice(1)}.`;
  }
  return disabled;
}

/**
 * Why `field` of `section` can't be turned on or changed: an effect the canvas does not list, a pass the context does
 * not compose (its settings not shown), or a feature the device can't draw (shown disabled); undefined where it can
 */
function unavailable(section: CanvasSection, field: string, ctx: ApiContext, label?: string): string | undefined {
  const { plugin } = ctx;
  const named = EffectNames[field] ?? label ?? field;
  if (EffectFields[section]?.includes(field) && !plugin.canvas3dEffects.has(field)) {
    return `This viewer does not draw ${named}.`;
  }
  const pass = PassFields[section]?.[field];
  if (pass && !plugin.canvas3dPasses.has(pass as never)) return `This viewer does not draw ${named}.`;
  const feature = featureOf(section, field);
  const graphics = plugin.canvas3d?.graphics;
  if (!feature || !graphics) return undefined;
  const reason = getUnsupportedReasons(graphics, plugin.canvas3dEffects.all, plugin.canvas3dPasses)[feature];
  return reason ? `This device can't draw ${named}: ${reason}.` : undefined;
}

/**
 * A change of an effect the canvas does not draw (its settings not shown) or the device can't: refused, the effect
 * named. `params`: the section's (`sectionParams`: the Effects section's those of the listed effects not built in)
 */
function checkDrawn(
  section: CanvasSection,
  params: PD.Params,
  current: Record<string, unknown>,
  given: Record<string, unknown>,
  ctx: ApiContext,
): ApiFailure | undefined {
  const fields =
    section === 'effects'
      ? Object.keys(params)
      : section === 'background'
        ? Object.keys(params).filter((id) => isUnderlayField(section, id))
        : [...(EffectFields[section] ?? []), ...Object.keys(PassFields[section] ?? {})];
  for (const id of fields) {
    if (!(id in given) || PD.isParamEqual(params[id], current[id], given[id])) continue;
    const reason = unavailable(section, id, ctx, params[id].label?.toLowerCase());
    if (reason) return ApiResult.fail('unavailable', reason);
  }
  return undefined;
}

/** How a change of a field is said in the History ("Background white", "Shadows on"). */
const SectionNames: Readonly<Record<string, string>> = {
  color: 'Background',
  transparent: 'Transparent background',
  style: 'Background style',
  occlusion: 'Occlusion',
  shadow: 'Shadows',
  outline: 'Outline',
  glowLight: 'Glow light',
  light: 'Light',
  fog: 'Fog',
  multiSample: 'Multi-sampling',
  volumeResolutionScale: 'Volume resolution',
};

/**
 * A section's values, read from the canvas's props; the Effects section's with the default of an effect of `params`
 * (`sectionParams`) that has no value yet (off until set)
 */
export function sectionValues(
  section: CanvasSection,
  p: Canvas3DProps,
  params?: PD.Params,
  /** the canvas context's display range (the light mode's, with the canvas's props) */
  displayRange: DisplayRangeSetting = 'standard',
): Record<string, unknown> {
  switch (section) {
    case 'background': {
      const values: Record<string, unknown> = {
        color: p.renderer.backgroundColor,
        transparent: p.transparentBackground,
        style: p.postprocessing.background,
      };
      // the listed underlays' values, their defaults where not set (off until set)
      const pp = p.postprocessing as Record<string, unknown>;
      for (const [id, param] of Object.entries(params ?? {})) {
        if (isUnderlayField(section, id)) values[id] = pp[id] ?? param.defaultValue;
      }
      return values;
    }
    case 'lighting':
      return {
        light: getLightMode(p, displayRange),
        occlusion: p.postprocessing.occlusion,
        shadow: p.postprocessing.shadow,
        outline: p.postprocessing.outline,
        glowLight: p.postprocessing.glowLight,
        dof: p.postprocessing.dof,
        fog: p.cameraFog,
      };
    case 'camera':
      return p.camera as unknown as Record<string, unknown>;
    case 'clipping':
      return p.cameraClipping as unknown as Record<string, unknown>;
    case 'xr':
      return p.xr as unknown as Record<string, unknown>;
    case 'advanced':
      return {
        illumination: p.illumination,
        multiSample: p.multiSample,
        sharpening: p.postprocessing.sharpening,
        bloom: p.postprocessing.bloom,
        toneMapping: p.postprocessing.toneMapping,
        colorSpace: p.renderer.colorSpace,
        volumeResolutionScale: p.volumeResolutionScale,
      };
    case 'effects': {
      // the values of the listed effects not built in, their defaults where not set; other keys of the props (an
      // effect not listed, a stray one a snapshot or MVS brought) not of the section, kept as they are
      const pp = p.postprocessing as Record<string, unknown>;
      const values: Record<string, unknown> = {};
      for (const [id, param] of Object.entries(params ?? {})) values[id] = pp[id] ?? param.defaultValue;
      return values;
    }
  }
}

/**
 * The canvas props a section's values set; `before`: the section's values before (`sectionValues`), the light mode's
 * preset then set only where the mode changed (another writer's colour space or tone mapping kept)
 */
export function sectionProps(
  section: CanvasSection,
  v: Record<string, any>,
  before?: Record<string, unknown>,
): PartialCanvas3DProps {
  switch (section) {
    case 'background': {
      // the underlays' values (an extension's: their keys in the post-processing props)
      const { color, transparent, style, ...underlays } = v;
      return {
        renderer: { backgroundColor: color },
        transparentBackground: transparent,
        postprocessing: { background: style, ...underlays } as PartialCanvas3DProps['postprocessing'],
      };
    }
    case 'lighting': {
      // the light mode's canvas props (a preset: set again as they are where it is unchanged and there is no `before`;
      // none for custom); its display range the context's (`sectionContextProps`)
      const light = lightModeProps(lightChange(v, before))?.canvas;
      return {
        ...(light ? { renderer: light.renderer } : {}),
        postprocessing: {
          ...light?.postprocessing,
          occlusion: v.occlusion,
          shadow: v.shadow,
          outline: v.outline,
          glowLight: v.glowLight,
          dof: v.dof,
        },
        cameraFog: v.fog,
      };
    }
    case 'camera':
      return { camera: v as never };
    case 'clipping':
      return { cameraClipping: v as never };
    case 'xr':
      return { xr: v as never };
    case 'advanced':
      return {
        illumination: v.illumination,
        multiSample: v.multiSample,
        postprocessing: { sharpening: v.sharpening, bloom: v.bloom, toneMapping: v.toneMapping },
        renderer: { colorSpace: v.colorSpace as ColorSpace },
        volumeResolutionScale: v.volumeResolutionScale,
      };
    case 'effects':
      return { postprocessing: v as PartialCanvas3DProps['postprocessing'] };
  }
}

/** The light mode the Lighting section's values `v` set: none (`custom`) where it is the one of `before` */
function lightChange(v: Record<string, any>, before: Record<string, unknown> | undefined) {
  const light = v.light ?? 'custom';
  return before && before.light === light ? 'custom' : light;
}

/**
 * The canvas context's props a section's values set: the light mode's display range (`lightModeProps`); `before` as
 * in `sectionProps`
 */
export function sectionContextProps(
  section: CanvasSection,
  v: Record<string, any>,
  before?: Record<string, unknown>,
): { displayRange: DisplayRangeSetting } | undefined {
  if (section !== 'lighting') return undefined;
  const context = lightModeProps(lightChange(v, before))?.context;
  return context ? { displayRange: context.displayRange } : undefined;
}

const pp = Canvas3DParams.postprocessing.params;
/** A mapped param's 'on' case's params (Mol*'s own on/off props). */
const onParams = (m: PD.Any): PD.Params =>
  m.type === 'mapped' && m.map('on').type === 'group' ? (m.map('on') as PD.Group<any>).params : {};
const { enabled: _enabled, ...illuminationSettings } = Canvas3DParams.illumination.params;

export const SettingsParams = {
  section: PD.Select<CanvasSection>('background', PD.arrayToOptions(Object.keys(CanvasSections) as CanvasSection[])),
  values: PD.Value<Record<string, unknown>>({}),
};
/** The lighting's switches (api.md §1): each off, or on with its settings (given: set; absent: kept). */
export const LightingParams = {
  occlusion: SwitchParam(onParams(pp.occlusion), { description: 'Ambient occlusion: { name: "on", params } or off' }),
  shadow: SwitchParam(onParams(pp.shadow), { description: 'Shadows: { name: "on", params } or off' }),
  outline: SwitchParam(onParams(pp.outline), { description: 'Outline: { name: "on", params } or off' }),
  fog: SwitchParam(onParams(Canvas3DParams.cameraFog), { description: 'Fog: { name: "on", params } or off' }),
  illumination: SwitchParam(illuminationSettings, {
    description: 'Path-traced global illumination: { name: "on", params } or off',
  }),
};
export const CameraParams = {
  mode: OptionalParam(
    PD.Select<'perspective' | 'orthographic'>(
      'perspective',
      PD.arrayToOptions(['perspective', 'orthographic'] as const),
    ),
  ),
  fov: OptionalParam(
    PD.Numeric(45, { min: 10, max: 130, step: 1 }, { label: 'Field of view', description: 'Field of view in degrees' }),
  ),
};
/** The graphics backends by id, as said ("Switched to WebGPU."); the classic simple settings' labels. */
export const BackendLabels: Readonly<Record<string, string>> = {
  webgpu: 'WebGPU',
  webgl2: 'WebGL 2',
  webgl: 'WebGL 1',
};
export const BackendParams = {
  backend: PD.Select<string>(
    'webgpu',
    [
      ['webgpu', BackendLabels.webgpu],
      ['webgl2', BackendLabels.webgl2],
      ['webgl', BackendLabels.webgl],
    ],
    { description: 'The graphics backend: webgpu, webgl2 or webgl (WebGL 1); the scene is kept' },
  ),
};
export const XrParams = {
  on: PD.Boolean(true, { description: 'Enter (true) or leave (false) the headset view' }),
};
export const ClippingParams = {
  // As Canvas3D's `cameraClipping.radius`: how much is clipped away, around the camera's target.
  clip: OptionalParam(
    PD.Numeric(
      0,
      { min: 0, max: 99, step: 1 },
      { label: 'Clip (%)', description: 'Percent of the scene clipped away (0: none)' },
    ),
  ),
  far: OptionalParam(PD.Boolean(true, { label: 'Hide distant scene', description: 'Hide the scene in the distance' })),
};

const canvasModule = ['canvas'] as const;

/** A section's values given, checked against its params: the fields it has, a mapped one with the name of an option. */
function checkSection(params: PD.Params, given: Record<string, unknown>): ApiFailure | undefined {
  const checked = checkValues(params, given);
  if (ApiResult.isFailure(checked)) return checked;
  for (const [key, value] of Object.entries(given)) {
    const p = params[key];
    if (!p || p.type !== 'mapped') continue;
    const names = p.select.options.map((o) => o[0]);
    const name = value && typeof value === 'object' ? (value as { name?: unknown }).name : undefined;
    if (typeof name !== 'string' || !names.includes(name)) {
      return ApiResult.fail('invalid', `'${key}' takes a name and params.`, `Names: ${names.join(', ')}.`);
    }
  }
  return undefined;
}

function props(ctx: ApiContext): Canvas3DProps | undefined {
  return ctx.plugin.canvas3d?.props;
}

function set(ctx: ApiContext, change: PartialCanvas3DProps, did: string) {
  ctx.plugin.setCanvas3DProps(change);
  return ApiResult.ok(did, { view: true });
}

/** A mapped param's 'on' case's defaults. */
const defaultsOf = (m: PD.Any) => (m.type === 'group' ? structuredClone(PD.getDefaultValues(m.params)) : {});

/** Checks a definition against its own params, then lists it with the others. */
const typed = <P extends PD.Params>(d: OperationDefinition<P, unknown>) => d as OperationDefinition<any, any>;

/**
 * `given` with each mapped value completed (`{ name: 'on' }`, its params left out or in part): its params over the
 * current case's where it names the current one, else over the case's defaults; the effects read every param of
 * their case, so a value set without them would throw in every frame
 */
function completeMapped(params: PD.Params, current: Record<string, unknown>, given: Record<string, unknown>) {
  const out: Record<string, unknown> = {};
  for (const [key, value] of Object.entries(given)) {
    const param = params[key];
    if (param?.type !== 'mapped' || !value || typeof value !== 'object' || !('name' in value)) {
      out[key] = value;
      continue;
    }
    const { name, params: own } = value as { name: string; params?: unknown };
    const at = current[key] as { name: string; params: unknown } | undefined;
    const caseParam = param.map(name);
    const base = at?.name === name ? at.params : caseParam.defaultValue;
    const merged =
      own && typeof own === 'object' && base && typeof base === 'object' ? { ...base, ...own } : (own ?? base);
    out[key] = {
      name,
      params: caseParam.type === 'group' ? PD.normalizeParams(caseParam.params, merged, 'all') : merged,
    };
  }
  return out;
}

export const canvasSettingsOperations = (): {
  area: string;
  name: string;
  operation: OperationDefinition<any, any>;
}[] => [
  {
    area: 'canvas',
    name: 'settings',
    operation: typed({
      id: 'canvas.settings',
      title: 'Change canvas settings',
      params: SettingsParams,
      modules: canvasModule,
      surface: {
        kind: 'ui-only',
        reason: "The Canvas card's sections; tools use lighting, illumination, camera, clipping",
      },
      async run({ section, values }, ctx) {
        const p = props(ctx);
        if (!p) return ApiResult.fail('unavailable', 'There is no canvas.');
        const params = sectionParams(section, ctx.plugin.canvas3dEffects);
        const problem = checkSection(params, values);
        if (problem) return problem;
        const range = ctx.plugin.canvas3dContext?.props.displayRange ?? 'standard';
        const current = sectionValues(section, p, params, range);
        const undrawn = checkDrawn(section, params, current, values, ctx);
        if (undrawn) return undrawn;
        const next = { ...current, ...completeMapped(params, current, values) };
        if (PD.areEqual(params, current, next)) {
          return ApiResult.already(`The ${section} settings are already so.`);
        }
        const said = changeWords(params, current, next, SectionNames);
        const done = set(
          ctx,
          sectionProps(section, next, current),
          `Changed the ${section} settings${said.length ? `: ${said.join(', ')}` : ''}.`,
        );
        // the light mode's display range: the canvas context's
        const context = sectionContextProps(section, next, current);
        if (context && context.displayRange !== range) ctx.plugin.setCanvas3DContextProps(context);
        return done;
      },
    }),
  },
  {
    area: 'canvas',
    name: 'lighting',
    operation: typed({
      id: 'canvas.lighting',
      title: 'Change the lighting',
      params: LightingParams,
      modules: canvasModule,
      async run(v, ctx) {
        const p = props(ctx);
        if (!p) return ApiResult.fail('unavailable', 'There is no canvas.');
        const keys = (['occlusion', 'shadow', 'outline', 'fog', 'illumination'] as const).filter(
          (k) => v[k] !== undefined,
        );
        if (!keys.length) {
          return ApiResult.fail(
            'invalid',
            'Change what?',
            'occlusion, shadow, outline, fog or illumination: { name: "on" } (with params to set) or { name: "off" }.',
          );
        }
        // An effect or pass the canvas does not draw is not turned on: it would show nothing.
        for (const k of ['occlusion', 'shadow', 'outline'] as const) {
          const reason = v[k]?.name === 'on' && unavailable('lighting', k, ctx);
          if (reason) return ApiResult.fail('unavailable', reason);
        }
        const unlit = v.illumination?.name === 'on' && unavailable('advanced', 'illumination', ctx);
        if (unlit) return ApiResult.fail('unavailable', unlit);
        // Absent: kept; off; on: its current settings (or the defaults), the given ones over them (api.md §1).
        const switched = (current: { name: string; params: any }, given: SwitchValue | undefined, m: PD.Any) =>
          given === undefined
            ? current
            : given.name === 'off'
              ? { name: 'off', params: {} }
              : {
                  name: 'on',
                  params: {
                    ...(current.name === 'on' ? current.params : defaultsOf(m.type === 'mapped' ? m.map('on') : m)),
                    ...(given.params ?? {}),
                  },
                };
        const illumination =
          v.illumination === undefined
            ? p.illumination
            : v.illumination.name === 'off'
              ? { ...p.illumination, enabled: false }
              : { ...p.illumination, ...(v.illumination.params ?? {}), enabled: true };
        const change = {
          postprocessing: {
            occlusion: switched(p.postprocessing.occlusion, v.occlusion, pp.occlusion),
            shadow: switched(p.postprocessing.shadow, v.shadow, pp.shadow),
            outline: switched(p.postprocessing.outline, v.outline, pp.outline),
          },
          cameraFog: switched(p.cameraFog, v.fog, Canvas3DParams.cameraFog),
          illumination,
        };
        const before = {
          postprocessing: {
            occlusion: p.postprocessing.occlusion,
            shadow: p.postprocessing.shadow,
            outline: p.postprocessing.outline,
          },
          cameraFog: p.cameraFog,
          illumination: p.illumination,
        };
        if (JSON.stringify(change) === JSON.stringify(before)) return ApiResult.already('The lighting is already so.');
        const said = keys.map((k) => `${k} ${v[k]!.name}`);
        return set(ctx, change as PartialCanvas3DProps, `Lighting: ${said.join(', ')}.`);
      },
    }),
  },
  // The graphics backend, switched with the scene kept (`PluginContext.setGraphicsBackends`): the representations are
  // made again on the new context, so not a history step (the scene is as it was), as XR's view is not.
  {
    area: 'canvas',
    name: 'backend',
    operation: typed({
      id: 'canvas.backend',
      title: 'Switch the graphics backend',
      params: BackendParams,
      modules: canvasModule,
      history: false,
      // Without a canvas the `canvas` module says so; with one, whether there is another backend to switch to.
      when: (ctx) =>
        !ctx.plugin.canvas3d || graphicsBackendIds(ctx.plugin).length > 1
          ? true
          : 'This viewer has one graphics backend.',
      async run({ backend }, ctx) {
        const canvas = ctx.plugin.canvas3d;
        if (!canvas) return ApiResult.fail('unavailable', 'There is no canvas.');
        const ids = graphicsBackendIds(ctx.plugin);
        const label = BackendLabels[backend] ?? backend;
        if (!ids.includes(backend)) {
          return ApiResult.fail(
            'invalid',
            `This viewer has no ${label} backend.`,
            `Backends: ${ids.map((id) => BackendLabels[id] ?? id).join(', ')}.`,
          );
        }
        if (canvas.graphics?.capabilities.backend === backend) return ApiResult.already(`Already drawn with ${label}.`);
        const descriptors = ctx.plugin.graphicsBackends.filter((b) => b.id === backend);
        if (!(await ctx.plugin.setGraphicsBackends(descriptors))) {
          return ApiResult.fail('failed', `Could not switch to ${label}: this browser or device cannot create it.`);
        }
        return ApiResult.ok(`Switched to ${label}.`, { view: true });
      },
    }),
  },
  // WebXR (Canvas3D's `xr`): the headset takes the view until it is left; the browser asks the person first.
  {
    area: 'canvas',
    name: 'xr',
    operation: typed({
      id: 'canvas.xr',
      title: 'Enter or leave XR',
      params: XrParams,
      modules: canvasModule,
      history: false,
      // Without a canvas the `canvas` module says so; with one, whether WebXR is there.
      when: (ctx) => {
        const xr = ctx.plugin.canvas3d?.xr;
        return !xr || xr.isSupported.value ? true : 'XR is not supported by this browser or device.';
      },
      async run({ on }, ctx) {
        const xr = ctx.plugin.canvas3d?.xr;
        if (!xr) return ApiResult.fail('unavailable', 'There is no canvas.');
        if (!xr.isSupported.value)
          return ApiResult.fail('unavailable', 'XR is not supported by this browser or device.');
        const presenting = xr.isPresenting.value;
        const next = on;
        if (next === presenting) return ApiResult.already(next ? 'Already in XR.' : 'Not in XR.');
        if (!next) {
          await xr.end();
          return ApiResult.ok('Left XR.', { view: true });
        }
        // `request` reports a failure on `requestFailed` rather than throwing.
        let failed: unknown;
        const sub = xr.requestFailed.subscribe((e) => {
          failed = e;
        });
        try {
          await xr.request();
        } finally {
          sub.unsubscribe();
        }
        if (failed !== undefined) {
          return ApiResult.fail(
            'failed',
            `Could not enter XR: ${failed instanceof Error ? failed.message : String(failed)}`,
          );
        }
        return ApiResult.ok('Entered XR.', { view: true });
      },
    }),
  },
  {
    area: 'canvas',
    name: 'camera',
    operation: typed({
      id: 'canvas.camera',
      title: 'Set the camera',
      params: CameraParams,
      modules: canvasModule,
      async run(v, ctx) {
        const { mode, fov } = v as { mode?: 'perspective' | 'orthographic'; fov?: number };
        const p = props(ctx);
        if (!p) return ApiResult.fail('unavailable', 'There is no canvas.');
        if (mode === undefined && fov === undefined) {
          return ApiResult.fail('invalid', 'Change what?', 'mode (perspective, orthographic) or fov (degrees).');
        }
        const nextMode = mode ?? p.camera.mode;
        const nextFov = fov ?? p.camera.fov;
        if (nextMode === p.camera.mode && nextFov === p.camera.fov)
          return ApiResult.already('The camera is already so.');
        return set(ctx, { camera: { mode: nextMode, fov: nextFov } }, `Camera: ${nextMode}, ${nextFov}°.`);
      },
    }),
  },
  {
    area: 'canvas',
    name: 'clipping',
    operation: typed({
      id: 'canvas.clipping',
      title: 'Clip the scene',
      params: ClippingParams,
      modules: canvasModule,
      async run(v, ctx) {
        const { clip, far: farGiven } = v as { clip?: number; far?: boolean };
        const p = props(ctx);
        if (!p) return ApiResult.fail('unavailable', 'There is no canvas.');
        if (clip === undefined && farGiven === undefined) {
          return ApiResult.fail('invalid', 'Change what?', 'clip (percent clipped away) or far (true or false).');
        }
        // Absent: kept (api.md §1).
        const radius = clip === undefined ? p.cameraClipping.radius : Math.max(0, Math.min(99, clip));
        const far = farGiven ?? p.cameraClipping.far;
        if (p.cameraClipping.radius === radius && p.cameraClipping.far === far) {
          return ApiResult.already('The clipping is already so.');
        }
        const said = radius ? `${radius}% clipped away` : 'nothing clipped';
        return set(ctx, { cameraClipping: { radius, far } }, `Clipping: ${said}${far ? ', far plane on' : ''}.`);
      },
    }),
  },
];
