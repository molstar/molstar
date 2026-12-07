/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { SmaaParams } from '../passes/params.js';
import { BlendShaderCode, EdgesShaderCode, SmaaPass, WeightsShaderCode } from '../passes/smaa.js';
import type { AntialiasingMode } from './antialiasing-effect.js';

/**
 * SMAA, a mode of the antialiasing effect (`createAntialiasingEffect`): three passes, two targets of its own and its
 * lookup textures
 */
export const SmaaMode: AntialiasingMode<'smaa'> = {
  name: 'smaa',
  programs: [EdgesShaderCode, WeightsShaderCode, BlendShaderCode],
  defaults: PD.getDefaultValues(SmaaParams),
  // the weights' search along an edge, two pixels a step (and the bilinear fetch at its end), the edges a pixel about
  // each, the blend a pixel past
  reach: (params) => 2 * params.maxSearchSteps + 6,
  create: (ctx) => new SmaaPass(ctx.targets, ctx.input),
};
