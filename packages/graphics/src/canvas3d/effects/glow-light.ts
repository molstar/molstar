/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { GatherShaderCode, GlowLightPass, getGlowLightPixelReach, ReduceShaderCode } from '../passes/glow-light.js';
import type { ComposeProducer } from './compose.js';
import { GlowLightParam, type GlowLightEffectProps, isGlowLightActive, isGlowLightTransparent } from './params.js';

export { GlowLightParam, type GlowLightEffectProps };

/**
 * The glow light: emissive objects light the geometry near them (`GlowLightPass`), added by the compose program of the
 * draw path; not under illumination, whose tracing lights the scene from emissive surfaces itself
 */
export const GlowLightProducer: ComposeProducer<GlowLightEffectProps> = {
  id: 'glowLight',
  param: GlowLightParam,
  programs: [ReduceShaderCode, GatherShaderCode],
  isActive: (props, { scene, path }) => path === 'draw' && isGlowLightActive(scene, props),
  // its radius projected at the nearest depth (the pass's at the camera's target: no larger)
  reach: (props, { ppu }) => (props.name === 'on' ? getGlowLightPixelReach(props.params.radius * ppu) : 0),
  create({ drawPass, emissive, placeholder, width, height }) {
    const pass = new GlowLightPass(drawPass.targets, width, height);
    /** whether the last plan lit the transparent layer (its slot bound on) */
    let transparentActive = false;
    return {
      plan(b, io, props) {
        if (props.name !== 'on' || io.phase !== 'compose') return;
        const { camera, scene } = io;
        // the opaque emitters (shared with bloom where it draws the same); the transparent ones alone, at their own
        // depth, where the transparent layer casts and receives the light
        const emissiveTexture = emissive.texture(b, io, false);
        transparentActive = isGlowLightTransparent(scene, props, io.blendTransparency);
        const transparent = transparentActive
          ? {
              emissive: emissive.transparentTexture(b, io),
              depth: drawPass.depthTextureTransparent,
              color: io.transparentColor,
            }
          : undefined;
        pass.update(io.color, emissiveTexture, drawPass.depthTextureOpaque, props.params, camera, transparent);
        pass.render(b, camera.viewport);
      },
      bind(values, active) {
        // the draw path's compose program only (illumination's has no slot)
        if (!values.tGlowLight) return false;
        let needsUpdate = false;
        // off: the placeholders, nothing of the pass read (its targets destroyed when its instance is disposed)
        const texture = active ? pass.target.texture : placeholder;
        const transparentTexture = active ? pass.transparentTarget.texture : placeholder;
        if (active) {
          const size = values.uGlowLightTexSize;
          ValueCell.update(size, Vec2.set(size.ref.value, pass.target.getWidth(), pass.target.getHeight()));
          const grid = values.uGlowLightGridSize;
          ValueCell.update(grid, Vec2.set(grid.ref.value, ...pass.gridSize));
        }
        if (values.tGlowLight.ref.value !== texture) {
          ValueCell.update(values.tGlowLight, texture);
          needsUpdate = true;
        }
        if (values.dGlowLightEnable.ref.value !== active) {
          ValueCell.update(values.dGlowLightEnable, active);
          needsUpdate = true;
        }
        if (values.tGlowLightTransparent.ref.value !== transparentTexture) {
          ValueCell.update(values.tGlowLightTransparent, transparentTexture);
          needsUpdate = true;
        }
        const transparent = active && transparentActive;
        if (values.dGlowLightTransparent.ref.value !== transparent) {
          ValueCell.update(values.dGlowLightTransparent, transparent);
          needsUpdate = true;
        }
        return needsUpdate;
      },
      setSize: (w, h) => pass.setSize(w, h),
      getByteCount: () => pass.getByteCount(),
      dispose: () => pass.dispose(),
    };
  },
};
