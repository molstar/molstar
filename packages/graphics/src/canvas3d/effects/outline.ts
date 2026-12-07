/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import type { Color } from '@molstar/core/util/color';
import { type ColorSpace, colorToVec3 } from '@molstar/graphics/gl/renderer';
import { OutlinePass, OutlinesShaderCode } from '../passes/outline.js';
import type { ComposeProducer } from './compose.js';
import { getOutlineRadius } from '../passes/params.js';
import { OutlineParam, type OutlineEffectProps, isOutlineEnabled } from './params.js';

export { OutlineParam, type OutlineEffectProps };

/** Outlines at depth edges, drawn over the scene (and its transparent layer) by the compose program */
export const OutlineProducer: ComposeProducer<OutlineEffectProps> = {
  id: 'outline',
  param: OutlineParam,
  programs: [OutlinesShaderCode],
  isActive: (props, { ignoreOutline }) => isOutlineEnabled(props) && !ignoreOutline,
  // the edges a pixel about each, widened by its width in heights of the frame (`getOutlineRadius`)
  reach: (props, { frameHeight }) => (props.name === 'on' ? getOutlineRadius(props.params.width, frameHeight) + 1 : 0),
  create({ drawPass, placeholder, width, height }) {
    const { graphics } = drawPass.targets;
    const outline = new OutlinePass(
      drawPass.targets,
      width,
      height,
      drawPass.depthTextureTransparent,
      drawPass.depthTextureOpaque,
    );
    /** what `bind` reads of the last plan */
    let color = 0 as Color;
    let colorSpace: ColorSpace = 'display';
    let transparentOutline = false;
    let outlineRadius = 0;
    return {
      plan(b, io, props) {
        if (props.name !== 'on' || io.phase !== 'compose') return;
        const result = outline.update(
          io.camera,
          props.params,
          drawPass.depthTextureTransparent,
          drawPass.depthTextureOpaque,
        );
        transparentOutline = result.transparentOutline;
        outlineRadius = result.outlineRadius;
        color = props.params.color;
        colorSpace = io.renderer.props.colorSpace;
        if (b.drawing) {
          const { x, y, width, height } = io.camera.viewport;
          graphics.setViewport(x, y, width, height);
          graphics.setScissor(x, y, width, height);
        }
        outline.render(b);
      },
      bind(values, active) {
        let needsUpdate = false;
        // off: the placeholder, not the pass's target (destroyed when its instance is disposed)
        const texture = active ? outline.target.texture : placeholder;
        if (values.tOutlines.ref.value !== texture) {
          ValueCell.update(values.tOutlines, texture);
          needsUpdate = true;
        }
        if (values.dOutlineEnable.ref.value !== active) {
          ValueCell.update(values.dOutlineEnable, active);
          needsUpdate = true;
        }
        if (!active) return needsUpdate;
        ValueCell.update(values.uOutlineColor, colorToVec3(values.uOutlineColor.ref.value, color, colorSpace));
        // a uniform, not a define: the radius follows the frame's height, and a resize recompiles nothing
        ValueCell.updateIfChanged(values.uOutlineRadius, outlineRadius);
        if (values.dTransparentOutline.ref.value !== transparentOutline) {
          ValueCell.update(values.dTransparentOutline, transparentOutline);
          needsUpdate = true;
        }
        return needsUpdate;
      },
      setSize: (w, h) => outline.setSize(w, h),
      getByteCount: () => outline.getByteCount(),
      dispose: () => outline.dispose(),
    };
  },
};
