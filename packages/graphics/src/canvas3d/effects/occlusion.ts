/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { type ColorSpace, colorToVec3 } from '@molstar/graphics/gl/renderer';
import type { Scene } from '@molstar/graphics/gl/scene';
import {
  getMultiScaleReach,
  SsaoBlurShaderCode,
  SsaoPass,
  type SsaoProps,
  SsaoLevelTexels,
  SsaoShaderCode,
  updateOcclusionUpsample,
} from '../passes/ssao.js';
import { ImageTiles } from '../passes/image-tiles.js';
import { getSsaoBlurTexels } from '../passes/params.js';
import type { ComposeProducer } from './compose.js';
import { type ReachView, texelReach } from './reach.js';
import { OcclusionParam, type OcclusionProps, isSsaoEnabled, isTransparentSsaoEnabled } from './params.js';

export { OcclusionParam, type OcclusionProps };

/**
 * How far the samples land from their pixel, in frame pixels: the distance (Å) projected at the nearest depth, or
 * multi-scale's levels (`getMultiScaleReach`: the window's far end in the canvas's CSS pixels, a sample nearer the
 * camera farther on screen)
 */
function sampleReach(p: SsaoProps, view: ReachView) {
  if (p.multiScale.name !== 'on') return p.distance * view.ppu;
  const s = ImageTiles.reducedScale(Math.min(1, p.resolutionScale, 1 / view.pixelRatio));
  const screenScale = view.canvasHeight && view.canvasHeight > 0 ? view.frameHeight / view.canvasHeight : 1;
  return getMultiScaleReach(
    p.multiScale.params,
    s,
    view.frameWidth,
    view.frameHeight,
    view.pixelRatio * screenScale,
    view.fov,
  );
}

/** The blur's taps a side (`getSsaoBlurTexels`, its size by the frame's height) and the upsampling's, at scale `s` */
function blurReach(p: SsaoProps, s: number, frameHeight: number) {
  return texelReach(getSsaoBlurTexels(p.blurReach, frameHeight, s) + 1, 1 / s);
}

/**
 * Screen-space ambient occlusion (SSAO), darkening the scene in the compose program before fog. Under illumination
 * (its opaque occlusion traced) of the transparent layer only, drawn with the input
 */
export const OcclusionProducer: ComposeProducer<OcclusionProps> = {
  id: 'occlusion',
  param: OcclusionParam,
  programs: [SsaoShaderCode, SsaoBlurShaderCode],
  products: ['ssao', 'ssaoTransparent'],
  isProductDrawn: (key, props, scene) =>
    key === 'ssao'
      ? isSsaoEnabled(props)
      : props.enabled && isSsaoEnabled(props) && isTransparentSsaoEnabled(scene, props.occlusion.params as SsaoProps),
  isActive: (props, { scene, path }) =>
    isSsaoEnabled(props) && (path === 'draw' || isTransparentSsaoEnabled(scene, props.occlusion.params as SsaoProps)),
  // the samples (`sampleReach`), and the depth level's cell a far one reads, its center up to 1/32 of the distance
  // past it (a level's texel at most a sixteenth of it, `DepthLevels`); then the blur's half kernel and the upsampling,
  // in the pass's texels (`SsaoPass`'s scale)
  reach: (props, view) => {
    if (props.name !== 'on') return 0;
    const p = props.params;
    const s = ImageTiles.reducedScale(Math.min(1, p.resolutionScale, 1 / view.pixelRatio));
    return texelReach(sampleReach(p, view) * (1 + 1 / 32)) + blurReach(p, s, view.frameHeight);
  },
  // the samples past a tile read the context's depth levels: the near ones (the full depth, finer than the context,
  // `SsaoLevelTexels`), the blur and the upsampling stay in the tile
  contextReach: (props, { pixelRatio, frameHeight }) => {
    if (props.name !== 'on') return 0;
    const p = props.params;
    const s = ImageTiles.reducedScale(Math.min(1, p.resolutionScale, 1 / pixelRatio));
    return texelReach(2 * SsaoLevelTexels, 1 / s) + blurReach(p, s, frameHeight);
  },
  // its samples past the frame read the context's guard band
  guardReach: (props, view) => (props.name === 'on' ? texelReach(sampleReach(props.params, view)) : 0),
  create({ drawPass, placeholder, width, height }) {
    const { targets, packedDepth, depthTextureOpaque, depthTextureTransparent } = drawPass;
    const ssao = new SsaoPass(targets, width, height, packedDepth, depthTextureOpaque, depthTextureTransparent);
    /** what `bind` reads of the last plan */
    let params: SsaoProps | undefined;
    let scene: Scene | undefined;
    let colorSpace: ColorSpace = 'display';
    return {
      products: { ssao: ssao.ssaoDepthTexture, ssaoTransparent: ssao.ssaoDepthTransparentTexture },
      plan(b, io, props) {
        if (props.name !== 'on') return;
        params = props.params;
        scene = io.scene;
        colorSpace = io.renderer.props.colorSpace;
        // the canvas's CSS pixels in an image's (`PostprocessingPass.screenScale`)
        ssao.screenScale = drawPass.postprocessing.screenScale;
        // multi-sampling: a kernel a sample (the input of illumination is one frame)
        ssao.kernel = io.path === 'illumination' ? 0 : drawPass.postprocessing.occlusionKernel;
        // a tile of an image reads the frame's context past it
        ssao.frameContext = drawPass.frameContext;
        if (io.path === 'illumination') {
          // with the input, which its iterations reuse
          if (io.phase !== 'input') return;
          ssao.update(io.camera, io.scene, props.params, true);
          ssao.render(b, io.camera);
        } else {
          ssao.update(io.camera, io.scene, props.params);
          // the first sample's reused by the following ones (`setOcclusionOffset`)
          if (!io.reuseOcclusion) ssao.render(b, io.camera);
        }
      },
      bind(values, active) {
        let needsUpdate = false;
        // off: the placeholders, not the pass's textures (destroyed when its instance is disposed)
        const opaque = active ? ssao.ssaoDepthTexture : placeholder;
        const transparent = active ? ssao.ssaoDepthTransparentTexture : placeholder;
        if (values.tSsaoDepth.ref.value !== opaque) {
          ValueCell.update(values.tSsaoDepth, opaque);
          needsUpdate = true;
        }
        if (values.tSsaoDepthTransparent.ref.value !== transparent) {
          ValueCell.update(values.tSsaoDepthTransparent, transparent);
          needsUpdate = true;
        }
        if (values.dOcclusionEnable.ref.value !== active) {
          ValueCell.update(values.dOcclusionEnable, active);
          needsUpdate = true;
        }
        if (!active || !params || !scene) return needsUpdate;
        // the draw pass's compose blends the transparent layer's occlusion where it is drawn
        const includeTransparency = values.dOcclusionIncludeTransparency;
        if (includeTransparency) {
          const include = isTransparentSsaoEnabled(scene, params);
          if (includeTransparency.ref.value !== include) {
            ValueCell.update(includeTransparency, include);
            needsUpdate = true;
          }
        }
        const [w, h] = values.uTexSize.ref.value;
        if (updateOcclusionUpsample(values as any, ssao.ssaoDepthTexture, w, h)) needsUpdate = true;
        ValueCell.update(
          values.uOcclusionColor,
          colorToVec3(values.uOcclusionColor.ref.value, params.color, colorSpace),
        );
        return needsUpdate;
      },
      setSize: (w, h) => ssao.setSize(w, h),
      getByteCount: () => ssao.getByteCount(),
      dispose: () => ssao.dispose(),
    };
  },
};
