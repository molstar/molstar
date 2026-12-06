/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { type ScreenEffect, updateBounds } from './effect.js';
import { ToneMappingOperators, ToneMappingParam, type ToneMappingProps } from './params.js';
import { getToneMappingGreyExposure } from './tone-curves.js';
import '../passes/programs/tone-mapping.glsl-programs.js';
import '../passes/programs/tone-mapping.wgsl-programs.js';

export const ToneMappingSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  // the view's rectangle in uv (`updateBounds`): its reads within it (the bounded reads of both backends)
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the index in `ToneMappingOperators`; -1: a clamp (off, where the chain keeps light above 1) */
  uOperator: UniformSpec('i'),
  /** 2^exposure, the operator's grey exposure at the white added (`getToneMappingGreyExposure`) */
  uScale: UniformSpec('f'),
  /** the light shown as white (`ToneMappingParams.white`) */
  uWhite: UniformSpec('f'),
  /** the input in linear light (`EffectIO.linear`): not decoded, and encoded to sRGB also where clamped */
  uInputLinear: UniformSpec('b'),
  /**
   * the extended range (`EffectIO.extended`): the light above 1 kept, by the exposure alone (`uScale`), no curve or
   * clamp; encoded to sRGB, extended past 1
   */
  uExtended: UniformSpec('b'),
  /**
   * what a pixel's coordinates add to be the frame's (0 but in a tile of an image, `Camera.Crop`), from the top-left
   * on WebGPU, the bottom-left on WebGL (each backend's window coordinates): the dither is the frame's, a tile dithers
   * as the whole frame
   */
  uFrameOffset: UniformSpec('v2'),
};

/** The program, by name: its GLSL and WGSL registered by the program modules */
export const ToneMappingShaderCode = ShaderCode('tone-mapping');

/**
 * The output step: the boundary between the scene's light and display values, first of the colour
 * stage (before grading; `optics` before it sees the light above 1, the looks, antialiasing and
 * grain after it display values in 0..1). On: a tone curve (neutral, Reinhard, AgX, ACES) on the colour decoded to linear (sRGB),
 * scaled by the exposure (relative to the operator's grey at its white, `getToneMappingGreyExposure`: the mid-tones
 * kept whatever the white), divided by the curve at the
 * scaled white (`white`, 1: a white background white), encoded again; on the colour without its alpha (premultiplied
 * again after, the alpha kept). Off: drawn only where the chain's input keeps light above 1 (`EffectChain.setHdr`),
 * as a clamp. Its display values dithered, about a level (`dither_glsl`: none at black or white, fixed in screen space),
 * where not of the extended range: the gradients of the light (a glow, fog) not banded in the 8 bits they are written
 * to. Per sample (the samples averaged after the curve, so a bright edge is antialiased as displayed). In the
 * extended range (a canvas on an HDR screen, `EffectIO.extended`): the light shown as light, scaled by the exposure
 * alone (the curve and its white are for a standard screen: an export's)
 */
export const ToneMappingEffect: ScreenEffect<ToneMappingProps> = {
  id: 'toneMapping',
  param: ToneMappingParam,
  stage: 'color',
  classes: ['tone'],
  before: ['tint', 'grade'],
  order: -20,
  reads: [],
  programs: [ToneMappingShaderCode],
  isEnabled: (props) => props.name === 'on',
  create(ctx) {
    const values: Values<typeof ToneMappingSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uOperator: ValueCell.create(-1),
      uScale: ValueCell.create(1),
      uWhite: ValueCell.create(1),
      uInputLinear: ValueCell.create(false),
      uExtended: ValueCell.create(false),
      uFrameOffset: ValueCell.create(Vec2()),
    };
    // WebGL's window coordinates count from the bottom-left
    const fromBottom = ctx.graphics.capabilities.backend !== 'webgpu';
    const renderItem = ctx.graphics.createComputeRenderItem(
      'triangles',
      ToneMappingShaderCode,
      { ...ToneMappingSchema },
      values,
    );
    const renderable = createComputeRenderable(renderItem, values);
    return {
      plan(b, io, props) {
        if (values.tColor.ref.value !== io.input) {
          ValueCell.update(values.tColor, io.input);
          renderable.update();
        }
        if (b.drawing) {
          const extended = !!io.extended;
          ValueCell.updateIfChanged(values.uExtended, extended);
          if (extended) {
            ValueCell.updateIfChanged(values.uScale, props.name === 'on' ? 2 ** props.params.exposure : 1);
          } else if (props.name === 'on') {
            const { operator, exposure, white } = props.params;
            ValueCell.updateIfChanged(values.uOperator, Math.max(0, ToneMappingOperators.indexOf(operator)));
            ValueCell.updateIfChanged(values.uScale, 2 ** (exposure + getToneMappingGreyExposure(operator, white)));
            ValueCell.updateIfChanged(values.uWhite, white);
          } else {
            ValueCell.updateIfChanged(values.uOperator, -1);
          }
          ValueCell.updateIfChanged(values.uInputLinear, !!io.linear);
          // a tile's offset in its frame, in the target's pixels (the camera's viewport may be in CSS pixels)
          const { crop, viewport } = io.camera;
          const s = viewport.height > 0 ? io.viewport.height / viewport.height : 1;
          const oy = crop?.enabled ? (fromBottom ? crop.fullHeight - crop.offsetY - viewport.height : crop.offsetY) : 0;
          const fo = values.uFrameOffset.ref.value;
          const fx = crop?.enabled ? Math.round(crop.offsetX * s) : 0;
          const fy = Math.round(oy * s);
          if (fo[0] !== fx || fo[1] !== fy) ValueCell.update(values.uFrameOffset, Vec2.set(fo, fx, fy));
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'tone-mapping' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
