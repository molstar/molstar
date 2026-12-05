/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type ScreenEffect, updateBounds } from '@molstar/graphics/canvas3d/effects/effect';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
// its programs, per backend (a build of one backend stubs the other's module)
import './pixelate.glsl-programs.js';
import './pixelate.wgsl-programs.js';

export const PixelateParams = {
  // not `size`, which was pixels (its blocks the smaller the larger the image); a saved `size` is dropped, the default
  // taken. A quantity of the image (graphics spec, effects.md §1)
  blockSize: PD.Numeric(
    0.0075,
    { min: 0.002, max: 0.06, step: 0.0005 },
    {
      description: 'The side of a block in heights of the image (0.0075: 8 pixels at 1080p); 2 pixels at least',
      immediateUpdate: true,
    },
  ),
  levels: PD.Numeric(
    0,
    { min: 0, max: 16, step: 1 },
    { description: 'Colour levels per channel (0: all, 2 and up: a retro palette)', immediateUpdate: true },
  ),
};

export const PixelateParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(PixelateParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Pixelate',
    description: 'The image in square blocks, optionally with few colour levels',
    hideIf: (p) => p.enabled === false,
  },
);

export type PixelateProps = PD.Values<{ v: typeof PixelateParam }>['v'];

const PixelateSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  // the view's rectangle in uv (`updateBounds`): its reads within it, its blocks about its center
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  uSize: UniformSpec('f'),
  uLevels: UniformSpec('f'),
};

/**
 * A block's side in pixels for `blockSize` in heights of a view `height` pixels high: whole pixels (the blocks alike),
 * 2 at least
 */
export function getPixelateBlockPixels(blockSize: number | undefined, height: number) {
  // the default's where none is given (values set without it, not normalized)
  const size = Number.isFinite(blockSize) ? blockSize! : PixelateParams.blockSize.defaultValue;
  return Math.max(2, Math.round(size * height));
}

/** The program, by name: its GLSL and WGSL registered by the program modules */
export const PixelateShaderCode = ShaderCode('pixelate');

/**
 * Pixelate: the image in blocks of `blockSize` heights of the view (`getPixelateBlockPixels`), each the average of 4x4 filtered reads across it (about 64 pixels),
 * the blocks laid from the view's center (the same on both backends, whose y run opposite ways; a stereo eye its own);
 * with `levels` each channel to that many levels (premultiplied: the colour without its alpha). In the final group
 * after sharpening (CAS would sharpen the blocks' edges), before a grain (applied to the blocks) and the colour vision
 * simulation; once on an accumulated image, after antialiasing (which would blur the blocks' edges). Under the helpers
 * (`belowHelpers`): the gizmos, the corner axes and the scale line drawn over the blocks, not pixelated (then per
 * sample where they are, the blocks laid on the same grid in every sample)
 */
export const PixelateEffect: ScreenEffect<PixelateProps> = {
  id: 'pixelate',
  param: PixelateParam,
  stage: 'final',
  classes: ['pixelate'],
  after: ['sharpen'],
  before: ['grain', 'simulate'],
  order: 0,
  phase: 'output',
  belowHelpers: true,
  reads: [],
  programs: [PixelateShaderCode],
  isEnabled: (props) => props.name === 'on',
  create(ctx) {
    const values: Values<typeof PixelateSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uSize: ValueCell.create(8),
      uLevels: ValueCell.create(0),
    };
    const renderItem = ctx.graphics.createComputeRenderItem(
      'triangles',
      PixelateShaderCode,
      { ...PixelateSchema },
      values,
    );
    const renderable = createComputeRenderable(renderItem, values);
    return {
      plan(b, io, props) {
        if (props.name !== 'on') return;
        if (values.tColor.ref.value !== io.input) {
          ValueCell.update(values.tColor, io.input);
          renderable.update();
        }
        if (b.drawing) {
          ValueCell.updateIfChanged(values.uSize, getPixelateBlockPixels(props.params.blockSize, io.viewport.height));
          ValueCell.updateIfChanged(values.uLevels, props.params.levels);
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'pixelate' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
