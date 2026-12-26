/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a file says of the canvas (plugin › Canvas › Look and device, The session): a look, a transition frame's props.
// It may be a stranger's: only the items there are, each of its param's kind and in its range. Loaded by an open alone.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginState } from '@molstar/engine/state';
import {
  Canvas3DParams,
  type Canvas3DProps,
  getPostprocessingParams,
} from '@molstar/graphics/canvas3d/canvas3d-params';
import { migrateCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { MaxLightCount } from '@molstar/graphics/gl/renderable/schema';
import type { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { type CanvasLookPatch, CanvasPropSides, LookEffectIds, type LookEffectSection, PP } from './look.js';
import { canvasLookParams } from './look-params.js';
import { fittedItems, isNumber, isRecord, type Items } from '../../values/fitted.js';

/** The most items a list of the canvas has: its lights, as many as are drawn. */
const MaxListed = MaxLightCount;

const numbersOf = (v: Items) => Object.fromEntries(Object.entries(v).filter(([, n]) => isNumber(n)));

const Flag = PD.Boolean(false);
const effect = (p: PD.Any) => PD.Group({ on: Flag, params: (p as PD.Mapped<any>).map('on') });

/** The look's items by section, as params. */
function lookFields(): PD.Params {
  const p = canvasLookParams();
  const { ambientColor, ambientIntensity, light, exposure, colorSpace, ...lighting } = p.lighting;
  const { adaptive, highlightColor, highlightStrength, selectColor, selectStrength, ...marks } = p.marking;
  const { markPrimaryColor, markSecondaryColor, ...marking } = marks;
  const { enabled, ...illumination } = (p.illumination.illumination as PD.Group<any>).params;
  const intensity = ((p.fog.fog as PD.Mapped<any>).map('on') as PD.Group<any>).params.intensity;
  return {
    background: PD.Group({ ...p.background, own: Flag }),
    lighting: PD.Group({
      light,
      ambient: PD.Group({ color: ambientColor, intensity: ambientIntensity }),
      exposure,
      colorSpace,
      params: PD.Group(lighting),
    }),
    ...Object.fromEntries(
      Object.entries(LookEffectIds).map(([section, id]) => [section as LookEffectSection, effect(PP[id])]),
    ),
    fog: PD.Group({ on: Flag, intensity }),
    illumination: PD.Group({ on: enabled, params: PD.Group(illumination) }),
    marking: PD.Group({
      highlightColor,
      highlightStrength,
      selectColor,
      selectStrength,
      markPrimaryColor,
      markSecondaryColor,
      adaptive,
      params: PD.Group(marking),
    }),
    camera: PD.Group(p.camera),
    clipping: PD.Group({ ...p.clipping, ghost: effect(p.clipping.ghost) }),
  };
}
let fields: PD.Params | undefined;

/** The look a file says, a patch over the defaults (`patchLook`); what is no look is an empty one. */
export function fittedLook(look: unknown): CanvasLookPatch {
  if (!isRecord(look)) return {};
  const out = fittedItems((fields ??= lookFields()), look, MaxListed);
  // by effect id, an extension's too
  if (isRecord(look.effectOrder)) out.effectOrder = numbersOf(look.effectOrder);
  return out as CanvasLookPatch;
}

/** The params of the look's side, of a group its items; `sides`: `CanvasPropSides` (an effect it lacks: an extension's). */
function lookSide(params: PD.Params, sides: Items): PD.Params {
  const out: PD.Params = {};
  for (const [k, p] of Object.entries(params)) {
    const side = sides[k];
    if (isRecord(side)) out[k] = PD.Group(lookSide((p as PD.Group<any>).params, side));
    else if (side !== 'device') out[k] = p;
  }
  return out;
}

/**
 * The canvas a file's transition frame says: its look items alone, so what is the device's stays as it is; `effects`:
 * the engine's, an extension's among them.
 */
export function fittedCanvas(canvas: unknown, effects: EffectList): PluginState.Snapshot['canvas3d'] {
  if (!isRecord(canvas) || !isRecord(canvas.props)) return undefined;
  const given = migrateCanvas3DProps(canvas.props) as Items;
  const all: PD.Params = {
    ...Canvas3DParams,
    postprocessing: PD.Group({ ...getPostprocessingParams(effects), ...Canvas3DParams.postprocessing.params }),
  };
  const params = lookSide(all, CanvasPropSides);
  // (what a group or a choice does not say is its default, as in every step)
  const props = PD.normalizeParams(params, fittedItems(params, given, MaxListed), 'children') as Items;
  const pp = given.postprocessing;
  if (isRecord(pp) && isRecord(pp.priority)) (props.postprocessing as Items).priority = numbersOf(pp.priority);
  return {
    props: props as unknown as Canvas3DProps,
    isPartial: true,
    ...(typeof canvas.ownBackground === 'boolean' ? { ownBackground: canvas.ownBackground } : {}),
  };
}
