/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { CasPass, CasShaderCode } from '../passes/cas.js';
import type { ScreenEffect } from './effect.js';
import { SharpeningParam, type SharpeningProps } from './params.js';

export { SharpeningParam, type SharpeningProps };

/** Contrast adaptive sharpening (CAS), last; once on an accumulated image (multi-sampling's), not on each sample */
export const SharpeningEffect: ScreenEffect<SharpeningProps> = {
  id: 'sharpening',
  param: SharpeningParam,
  stage: 'final',
  classes: ['sharpen'],
  order: 0,
  phase: 'output',
  reads: [],
  programs: [CasShaderCode],
  isEnabled: (props) => props.name === 'on',
  // CAS: the 3x3 about each pixel
  reach: () => 1,
  create(ctx) {
    const cas = new CasPass(ctx.graphics, ctx.input);
    return {
      plan(b, io, props) {
        if (props.name !== 'on') return;
        cas.update(io.input, props.params);
        cas.render(b, io.viewport, io.output);
      },
      setSize: (width, height) => cas.setSize(width, height),
      getByteCount: () => 0,
      dispose: () => cas.dispose(),
    };
  },
};
