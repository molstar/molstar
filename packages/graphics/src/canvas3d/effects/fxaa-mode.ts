/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { FxaaPass, FxaaShaderCode, getFxaaSearchLength } from '../passes/fxaa.js';
import { FxaaParams } from '../passes/params.js';
import type { AntialiasingMode } from './antialiasing-effect.js';

/** FXAA, a mode of the antialiasing effect (`createAntialiasingEffect`): one pass, no targets of its own */
export const FxaaMode: AntialiasingMode<'fxaa'> = {
  name: 'fxaa',
  programs: [FxaaShaderCode],
  defaults: PD.getDefaultValues(FxaaParams),
  // the edge's ends searched along it (`getFxaaSearchLength`), the subpixel blend a pixel past it
  reach: (params) => Math.ceil(getFxaaSearchLength(params.iterations)) + 1,
  create(ctx) {
    const pass = new FxaaPass(ctx.graphics, ctx.input);
    return {
      update: (input, params) => pass.update(input, params),
      render: (b, viewport, target) => pass.render(b, viewport, target),
      setSize: (width, height) => pass.setSize(width, height),
      getByteCount: () => 0,
      dispose: () => pass.dispose(),
    };
  },
};
