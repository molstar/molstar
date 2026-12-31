/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The look's items as params (plugin › Canvas › Look and device): each section of `CanvasLook` as the engine's
// params of the same meaning (Canvas3D's), so the canvas settings card draws every item with the one form and a new
// engine param is a row here, never a new control. Values in, a `canvas.set` patch out. Imported by a view only: the
// minimal bundle carries none of it.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { nameToLabel } from '@molstar/ui/text/labels';
import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import {
  type CanvasLook,
  type CanvasLookPatch,
  IlluminationLook,
  type LookEffect,
  type LookEffectSection,
  LookEffectIds,
  markTonesOf,
  PP,
} from './look.js';

type Group = PD.Group<any>;
const C = Canvas3DParams as Record<string, PD.Any>;
const R = (C.renderer as Group).params as Record<string, PD.Any>;
const pickParams = (params: Record<string, PD.Any>, keys: readonly string[]) =>
  Object.fromEntries(keys.filter((k) => k in params).map((k) => [k, params[k]])) as PD.Params;

const Environment: PD.Any = {
  ...(R.environment as PD.Mapped<any>),
  label: 'Environment light',
  select: PD.Select('off', [
    ['off', 'Off'],
    ['studio', 'Studio'],
    ['sky', 'Sky'],
    ['skybox', 'Background'],
    ['image', 'Image'],
  ]),
};

/** The look's sections, in the card's order (Background, Lighting and effects, Marking, Camera, Clipping). */
export const CanvasLookSections = [
  'background',
  'lighting',
  'occlusion',
  'shadow',
  'outline',
  'fog',
  'illumination',
  'depthOfField',
  'bloom',
  'glowLight',
  'toneMapping',
  'effectOrder',
  'marking',
  'camera',
  'clipping',
] as const;
export type CanvasLookSection = (typeof CanvasLookSections)[number];

/**
 * The effects' names as the card's sections read (sentence case), by effect id: the order's rows are named by these, not
 * by the id in words or the engine's title case. An effect not here (an extension's) is named by its id
 * in sentence case (`nameToLabel`).
 */
export const EffectNames: Readonly<Record<string, string>> = {
  occlusion: 'Occlusion',
  shadow: 'Shadow',
  outline: 'Outline',
  dof: 'Depth of field',
  bloom: 'Bloom',
  glowLight: 'Glow light',
  toneMapping: 'Tone mapping',
  antialiasing: 'Antialiasing',
  sharpening: 'Sharpening',
};

/** An effect's name by its id: `EffectNames`', else its id in sentence case (an extension's effect). */
export function effectName(id: string): string {
  return EffectNames[id] ?? nameToLabel(id);
}

/** The order's fields, each named as its effect (`effectName`). */
function orderFields(order: PD.Any): PD.Params {
  const fields = { ...(order as Group).params } as Record<string, PD.Any>;
  for (const id of Object.keys(fields)) fields[id] = { ...fields[id], label: effectName(id) };
  return fields;
}

/** An effect section's one param: the engine's on/off mapped param. */
const isEffect = (s: string): s is LookEffectSection => s in LookEffectIds;

const MarkingKeys = [
  'highlightColor',
  'highlightStrength',
  'selectColor',
  'selectStrength',
  'markPrimaryColor',
  'markSecondaryColor',
  'dimColor',
  'dimStrength',
  'markerPriority',
  'colorMarker',
] as const;

/**
 * Every section's params: the engine's, by the look's item names. The effects' order is the canvas's (`order`: the
 * engine's param over the effects it lists, `models.canvas.drawn`), no row where it lists none.
 */
export function canvasLookParams(order?: PD.Any): Record<CanvasLookSection, PD.Params> {
  const camera = (C.camera as Group).params as Record<string, PD.Any>;
  const clipping = (C.cameraClipping as Group).params as Record<string, PD.Any>;
  return {
    background: {
      color: R.backgroundColor,
      transparent: C.transparentBackground,
      style: ((PP.background as Group).params as Record<string, PD.Any>).variant,
    },
    lighting: {
      light: R.light,
      ambientColor: R.ambientColor,
      ambientIntensity: R.ambientIntensity,
      environment: Environment,
      exposure: R.exposure,
      colorSpace: R.colorSpace,
      xrayEdgeFalloff: R.xrayEdgeFalloff,
      celSteps: R.celSteps,
    },
    occlusion: { occlusion: PP.occlusion },
    shadow: { shadow: PP.shadow },
    outline: { outline: PP.outline },
    depthOfField: { depthOfField: PP.dof },
    bloom: { bloom: PP.bloom },
    glowLight: { glowLight: { ...PP.glowLight, label: EffectNames.glowLight } as PD.Any },
    toneMapping: { toneMapping: { ...PP.toneMapping, label: EffectNames.toneMapping } as PD.Any },
    effectOrder: order ? orderFields(order) : {},
    fog: { fog: C.cameraFog },
    // one row: the engine's group switched by its `enabled` (its look items), the rest behind the switch
    illumination: {
      illumination: PD.Group(pickParams((C.illumination as Group).params, IlluminationLook), {
        switchedBy: 'enabled',
      }) as PD.Any,
    },
    marking: {
      ...pickParams(R, MarkingKeys),
      // the look's own item (plugin › Selection › Marks): off, the colors above are drawn exactly as set
      adaptive: PD.Boolean(false, {
        label: 'Adapt the selection color',
        description:
          'Draw the selection in another color where the select color is lost on what is selected (an outline only on a selection you colored); off, the select and highlight colors as set',
      }),
      ...(C.marking as Group).params,
    },
    camera: { projection: camera.mode, fov: { ...camera.fov, label: 'Field of view' } as PD.Any },
    clipping: {
      radius: clipping.radius,
      near: clipping.near,
      far: clipping.far,
      minNear: clipping.minNear,
      radiusFactor: C.sceneRadiusFactor,
      ghost: C.clipGhost,
    },
  };
}

const mapped = (e: LookEffect | undefined = { on: false }) => ({
  name: e.on ? 'on' : 'off',
  params: e.on ? (e.params ?? {}) : {},
});
const effect = (m: { name: string; params?: object }): LookEffect =>
  m.name === 'on' ? { on: true, params: { ...(m.params ?? {}) } } : { on: false };

/** A section's values from the look (what its form shows). */
export function canvasLookValues(look: CanvasLook, section: CanvasLookSection): Record<string, unknown> {
  if (isEffect(section)) return { [section]: mapped(look[section]) };
  switch (section) {
    case 'effectOrder':
      return { ...(look.effectOrder ?? {}) };
    case 'background':
      return { color: look.background.color, transparent: look.background.transparent, style: look.background.style };
    case 'lighting':
      return {
        light: look.lighting.light,
        ambientColor: look.lighting.ambient.color,
        ambientIntensity: look.lighting.ambient.intensity,
        exposure: look.lighting.exposure,
        colorSpace: look.lighting.colorSpace ?? R.colorSpace.defaultValue,
        ...look.lighting.params,
      };
    case 'fog':
      return {
        fog: look.fog.on ? { name: 'on', params: { intensity: look.fog.intensity } } : { name: 'off', params: {} },
      };
    case 'illumination':
      return { illumination: { ...look.illumination.params, enabled: look.illumination.on } };
    case 'marking': {
      const { highlightColor, selectColor, highlightStrength, selectStrength } = look.marking;
      const tones = markTonesOf(look);
      return {
        highlightColor,
        highlightStrength,
        selectColor,
        selectStrength,
        markPrimaryColor: tones.primary,
        markSecondaryColor: tones.secondary,
        adaptive: look.marking.adaptive ?? false,
        ...look.marking.params,
      };
    }
    case 'camera':
      return { projection: look.camera.projection, fov: look.camera.fov };
    case 'clipping': {
      const { radius, near, far, minNear, radiusFactor, ghost } = look.clipping;
      return { radius, near, far, minNear, radiusFactor, ghost: mapped(ghost) };
    }
  }
}

/** The `canvas.set` patch of a section's values (the form's). */
export function canvasLookPatch(section: CanvasLookSection, v: Record<string, any>): CanvasLookPatch {
  if (isEffect(section)) return { [section]: effect(v[section]) };
  switch (section) {
    case 'effectOrder':
      return { effectOrder: { ...v } };
    case 'background':
      return { background: { color: v.color, transparent: v.transparent, style: v.style } };
    case 'lighting': {
      const { light, ambientColor, ambientIntensity, exposure, colorSpace, ...params } = v;
      return {
        lighting: {
          light,
          ambient: { color: ambientColor, intensity: ambientIntensity },
          exposure,
          colorSpace,
          params,
        },
      };
    }
    case 'fog':
      return v.fog.name === 'on' ? { fog: { on: true, intensity: v.fog.params.intensity } } : { fog: { on: false } };
    case 'illumination': {
      const { enabled, ...params } = v.illumination;
      return { illumination: { on: enabled, params } };
    }
    case 'marking': {
      const {
        highlightColor,
        selectColor,
        highlightStrength,
        selectStrength,
        markPrimaryColor,
        markSecondaryColor,
        adaptive,
        ...params
      } = v;
      return {
        marking: {
          highlightColor,
          selectColor,
          highlightStrength,
          selectStrength,
          markPrimaryColor,
          markSecondaryColor,
          adaptive,
          params,
        },
      };
    }
    case 'camera':
      return { camera: { projection: v.projection, fov: v.fov } };
    case 'clipping': {
      const { ghost, ...rest } = v;
      return { clipping: { ...rest, ghost: effect(ghost) } };
    }
  }
}
