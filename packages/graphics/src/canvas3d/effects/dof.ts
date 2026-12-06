/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { DofPass, DofShaderCode } from '../passes/dof.js';
import type { ScreenEffect } from './effect.js';
import { texelReach } from './reach.js';
import { DofParam, type DofEffectProps } from './params.js';

export { DofParam, type DofEffectProps };

/**
 * Depth of field: the image blurred by the depths' distance from the focus (before the helpers' overlay); once on an
 * accumulated image (multi-sampling's), with the last sample's depths, not on each sample, unless the overlay is drawn
 * (then per sample, see `EffectChain`'s `phaseOf`)
 */
export const DofEffect: ScreenEffect<DofEffectProps> = {
  id: 'dof',
  param: DofParam,
  stage: 'optics',
  classes: ['focus'],
  order: 0,
  phase: 'output',
  reads: ['depth', 'transparentDepth'],
  programs: [DofShaderCode],
  isEnabled: (props) => props.name === 'on',
  // the blur's samples `(n - 1) / 2` texels a side by its spread, `n` its size in device pixels (`DofPass`), filtered
  reach: (props, { pixelRatio }) =>
    props.name === 'on'
      ? texelReach(((Math.round(props.params.blurSize * pixelRatio) - 1) / 2) * props.params.blurSpread) + 1
      : 0,
  create(ctx) {
    const dof = new DofPass(ctx.targets, ctx.width, ctx.height);
    return {
      plan(b, io, props) {
        if (props.name !== 'on') return;
        const depth = io.products.get('depth');
        const transparentDepth = io.products.get('transparentDepth');
        // the frames drawing DOF draw both: the depth off the drawing buffer, the transparent depth as it reads it
        if (!depth || !transparentDepth) throw new Error('DOF reads the depth and transparent depth products');
        const { camera, scene } = io;
        dof.update(
          camera,
          io.input,
          depth.texture,
          transparentDepth.texture,
          props.params,
          scene.boundingSphereVisible,
        );
        dof.render(b, io.viewport, io.output);
      },
      setSize: (width, height) => dof.setSize(width, height),
      getByteCount: () => dof.getByteCount(),
      dispose: () => dof.dispose(),
    };
  },
};
