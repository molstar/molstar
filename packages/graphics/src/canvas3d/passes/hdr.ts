/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The colour chain's range: light above 1 (an emitter's colour times its strength, bloom, the glow
// light) kept in half-float colour targets up to the output step while something makes or maps it, the targets 8-bit
// otherwise (memory, bandwidth: the image as before)

import type { GraphicsContext, RenderTargetType } from '@molstar/graphics/gl/context';
import type { Scene } from '@molstar/graphics/gl/scene';
import { isBloomActive, isGlowLightActive } from '../effects/params.js';
import type { PostprocessingProps } from './postprocessing.js';

/**
 * The type of the colour targets while HDR is required: half-float where the context renders into it and filters it
 * (the colour targets are sampled linearly), else 8-bit (the chain as without HDR)
 */
export function getHdrColorType(graphics: GraphicsContext): RenderTargetType {
  const { halfFloatRenderTarget, halfFloatTextureLinear } = graphics.capabilities;
  return halfFloatRenderTarget && halfFloatTextureLinear ? 'fp16' : 'uint8';
}

/**
 * Whether the colour chain keeps light above 1 with `props` in `scene`: bloom or the glow light draws (they add light
 * above white), or the output step maps it (tone mapping on). `illumination`: on illumination's path, where the glow
 * light never draws (`GlowLightProducer`: the draw path's only)
 */
export function isHdrRequired(props: PostprocessingProps, scene: Scene, illumination = false) {
  return (
    isBloomActive(scene, props) ||
    (!illumination && isGlowLightActive(scene, props)) ||
    (props.enabled && props.toneMapping?.name === 'on')
  );
}
