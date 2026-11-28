/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { ShadowPass, ShadowsShaderCode } from '../passes/shadow.js';
import type { ComposeProducer } from './compose.js';
import { ShadowParam, type ShadowEffectProps, isShadowEnabled } from './params.js';

export { ShadowParam, type ShadowEffectProps };

/** Screen-space shadows (a ray march over the opaque depth), applied by the compose program; illumination traces its own */
export const ShadowProducer: ComposeProducer<ShadowEffectProps> = {
  id: 'shadow',
  param: ShadowParam,
  programs: [ShadowsShaderCode],
  isActive: (props, { path }) => path === 'draw' && isShadowEnabled(props),
  create({ drawPass, width, height }) {
    const { graphics } = drawPass.targets;
    const shadow = new ShadowPass(drawPass.targets, width, height, drawPass.depthTextureOpaque);
    return {
      plan(b, io, props) {
        if (props.name !== 'on' || io.phase !== 'compose') return;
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
        if (values.tShadows.ref.value !== shadow.target.texture) {
          ValueCell.update(values.tShadows, shadow.target.texture);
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
      // its render item goes with the context, as before it was a producer
      dispose: () => {},
    };
  },
};
