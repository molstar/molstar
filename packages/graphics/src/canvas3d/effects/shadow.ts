/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { ShadowPass, ShadowsShaderCode } from '../passes/shadow.js';
import type { ComposeProducer } from './compose.js';
import { texelReach } from './reach.js';
import { ShadowParam, type ShadowEffectProps, isShadowEnabled } from './params.js';

export { ShadowParam, type ShadowEffectProps };

/** Screen-space shadows (a ray march over the opaque depth), applied by the compose program; illumination traces its own */
export const ShadowProducer: ComposeProducer<ShadowEffectProps> = {
  id: 'shadow',
  param: ShadowParam,
  programs: [ShadowsShaderCode],
  isActive: (props, { path }) => path === 'draw' && isShadowEnabled(props),
  // the ray's march, its maximum distance projected at the nearest depth, and its filtered read
  reach: (props, { ppu }) => (props.name === 'on' ? texelReach(props.params.maxDistance * ppu) + 1 : 0),
  // a ray past the tile reads the context's depth: its own pixel stays
  contextReach: (props) => (props.name === 'on' ? 1 : 0),
  // a ray past the frame reads the context's guard band
  guardReach: (props, { ppu }) => (props.name === 'on' ? texelReach(props.params.maxDistance * ppu) + 1 : 0),
  create({ drawPass, placeholder, width, height }) {
    const { graphics } = drawPass.targets;
    const shadow = new ShadowPass(drawPass.targets, width, height, drawPass.depthTextureOpaque);
    return {
      plan(b, io, props) {
        if (props.name !== 'on' || io.phase !== 'compose') return;
        shadow.frameContext = drawPass.frameContext;
        shadow.update(io.camera, io.renderer.light, io.renderer.ambientColor, props.params);
        if (b.drawing) {
          const { x, y, width, height } = io.camera.viewport;
          graphics.setViewport(x, y, width, height);
          graphics.setScissor(x, y, width, height);
        }
        shadow.render(b);
      },
      bind(values, active) {
        // illumination's compose has no slot (its shadows traced)
        if (!values.dShadowEnable) return false;
        let needsUpdate = false;
        // off: the placeholder, not the pass's target (destroyed when its instance is disposed)
        const texture = active ? shadow.target.texture : placeholder;
        if (values.tShadows.ref.value !== texture) {
          ValueCell.update(values.tShadows, texture);
          needsUpdate = true;
        }
        if (values.dShadowEnable.ref.value !== active) {
          ValueCell.update(values.dShadowEnable, active);
          needsUpdate = true;
        }
        return needsUpdate;
      },
      setSize: (w, h) => shadow.setSize(w, h),
      getByteCount: () => shadow.getByteCount(),
      dispose: () => shadow.dispose(),
    };
  },
};
