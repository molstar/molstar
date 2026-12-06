/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import {
  BloomPass,
  DownShaderCode,
  getBloomLevelCount,
  getBloomPixelReach,
  getBloomReach,
  getBloomTileLevels,
  LuminosityShaderCode,
  UpShaderCode,
} from '../passes/bloom.js';
import type { ComposeProducer } from './compose.js';
import { BloomParam, type BloomEffectProps, isBloomActive } from './params.js';

export { BloomParam, type BloomEffectProps };

/**
 * Bloom: the glow of the bright (luminosity) or emissive parts, blurred, added over the scene by the compose program,
 * which then composites the scene over the background (the glow occludes it)
 */
export const BloomProducer: ComposeProducer<BloomEffectProps> = {
  id: 'bloom',
  param: BloomParam,
  programs: [LuminosityShaderCode, DownShaderCode, UpShaderCode],
  isActive: (props, { scene }) => isBloomActive(scene, props),
  // its chain's levels as the frame's height takes them (`BloomPass`: a tile draws the frame's)
  reach: (props, { frameHeight }) => {
    if (props.name !== 'on') return 0;
    const p = props.params;
    const { levels, spread } = getBloomReach(p.reach, getBloomLevelCount(frameHeight), frameHeight);
    return getBloomPixelReach(levels, spread);
  },
  // the levels within the budget in the tile, the coarser the frame's, gathered from the tiles (`getBloomTileLevels`)
  contextReach: (props, { frameHeight, budget }) => {
    if (props.name !== 'on') return 0;
    const p = props.params;
    const { levels, spread } = getBloomReach(p.reach, getBloomLevelCount(frameHeight), frameHeight);
    const tile = getBloomTileLevels(levels, spread, budget ?? Number.POSITIVE_INFINITY);
    return getBloomPixelReach(tile, spread);
  },
  // its coarser levels gathered by a first render of every tile: only past what a tile can overlap
  contextGathers: true,
  compositesBackground: true,
  create({ drawPass, emissive, placeholder, width, height }) {
    const bloom = new BloomPass(drawPass.targets, width, height);
    /** the last plan's: the scene in linear light (bloom blurred in display values, decoded where composed) */
    let linear = false;
    return {
      plan(b, io, props) {
        if (props.name !== 'on' || io.phase !== 'compose') return;
        const { renderer, camera } = io;
        const { params } = props;
        // the emissive render shared with the glow light where both draw the same emitters
        const emissiveTexture = params.mode === 'emissive' ? emissive.texture(b, io, params.transparency) : undefined;
        if (io.clearTransparentDepth && b.drawing) {
          b.begin(drawPass.depthTargetTransparent, { label: 'transparent depth clear' });
          renderer.clearDepth(true);
        }
        bloom.update(
          io.color,
          io.transparentColor,
          emissiveTexture,
          drawPass.depthTextureOpaque,
          drawPass.depthTextureTransparent,
          params,
          camera,
          io.opaqueFogged,
          io.blendTransparency,
          (linear = renderer.props.colorSpace === 'linear'),
          drawPass.frameContext,
        );
        bloom.render(b, camera.viewport);
      },
      bind(values, active) {
        let needsUpdate = false;
        // off: the placeholder, none of the pass's targets (destroyed when its instance is disposed)
        const texture = active ? bloom.compositeTarget.texture : placeholder;
        if (values.tBloom.ref.value !== texture) {
          ValueCell.update(values.tBloom, texture);
          needsUpdate = true;
        }
        if (values.dBloomEnable.ref.value !== active) {
          ValueCell.update(values.dBloomEnable, active);
          needsUpdate = true;
        }
        if (values.uBloomLinear) ValueCell.updateIfChanged(values.uBloomLinear, active && linear);
        return needsUpdate;
      },
      setSize: (w, h) => bloom.setSize(w, h),
      getByteCount: () => bloom.getByteCount(),
      dispose: () => bloom.dispose(),
    };
  },
};
