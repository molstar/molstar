/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What is likely drawn next compiled while the canvas is at rest: the candidates

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DPrecompileProps, Canvas3DProps } from './canvas3d.js';
import { type CanvasEffect, EffectOff } from './effects/effect-list.js';
import type { TransparencyMode } from './passes/draw.js';

export interface LikelyPropsContext {
  /** the effects the canvas draws, those the backend has the programs of (`EffectList.all`) */
  readonly effects: Iterable<CanvasEffect>;
  /** whether the context traces (`IlluminationPass.supported`) */
  readonly illumination: boolean;
  /** the transparency mode drawn with, and those the context has */
  readonly transparency: TransparencyMode;
  readonly transparencies: Iterable<TransparencyMode>;
}

/** An effect's value switched: off where it is on, else on with its defaults, as a settings panel sets it */
function getSwitchedValue(param: PD.Base<any>, value: { name: string } | undefined): unknown {
  if (value && value.name !== 'off') return EffectOff;
  const { type, select, map } = param as PD.Mapped<any>;
  if (type !== 'mapped') return undefined;
  const name =
    select.defaultValue !== 'off' ? select.defaultValue : select.options.map((o) => o[0]).find((o) => o !== 'off');
  return name === undefined ? undefined : { name, params: map(name).defaultValue };
}

/**
 * The props the next frames likely have in place of `props`, one change each, the likeliest and the slowest to compile
 * first: illumination, the camera's projection, each effect, the transparency mode. Not two changes together, nor
 * qualities: each multiplies what is compiled for a small chance of use
 */
export function* getLikelyProps(
  props: Canvas3DProps,
  { effects, illumination, transparency, transparencies }: LikelyPropsContext,
): Generator<Canvas3DPrecompileProps> {
  if (illumination) yield { illumination: { ...props.illumination, enabled: !props.illumination.enabled } };

  const { camera, postprocessing } = props;
  // no stereo without a perspective, as `Canvas3D.setProps`
  yield {
    camera:
      camera.mode === 'orthographic'
        ? { ...camera, mode: 'perspective' }
        : { ...camera, mode: 'orthographic', stereo: { name: 'off', params: {} } },
  };

  if (postprocessing.enabled) {
    const values = postprocessing as Record<string, any>;
    for (const { id, param } of effects) {
      const value = getSwitchedValue(param, values[id]);
      if (value) yield { postprocessing: { ...postprocessing, [id]: value } };
    }
  }

  for (const mode of transparencies) if (mode !== transparency) yield { transparency: mode };
}
