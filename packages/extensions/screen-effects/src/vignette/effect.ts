/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type ScreenEffect, updateBounds } from '@molstar/graphics/canvas3d/effects/effect';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
// its programs, per backend (a build of one backend stubs the other's module)
import './vignette.glsl-programs.js';
import './vignette.wgsl-programs.js';

export const VignetteParams = {
  strength: PD.Numeric(
    0.5,
    { min: 0, max: 1, step: 0.01 },
    { description: 'How far the edges go toward the color: 1 all the way', immediateUpdate: true },
  ),
  radius: PD.Numeric(
    0.75,
    { min: 0, max: 1.5, step: 0.01 },
    {
      description: "Where the darkening starts, from the view's center: 1 at its edges' middle",
      immediateUpdate: true,
    },
  ),
  softness: PD.Numeric(
    0.5,
    { min: 0.01, max: 1, step: 0.01 },
    { description: 'The width of the fade from the radius outward', immediateUpdate: true },
  ),
  color: PD.Color(Color(0x000000), { description: 'The color the edges go toward' }),
};

export const VignetteParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(VignetteParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Vignette',
    description: "The image's edges darkened toward a color",
    hideIf: (p) => p.enabled === false,
  },
);

export type VignetteProps = PD.Values<{ v: typeof VignetteParam }>['v'];

const VignetteSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  // the view's rectangle in uv (`updateBounds`): its center and aspect the vignette's (a stereo eye's own)
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  uStrength: UniformSpec('f'),
  uRadius: UniformSpec('f'),
  uSoftness: UniformSpec('f'),
  uColor: UniformSpec('v3'),
};

/** The program, by name: its GLSL and WGSL registered by the program modules */
export const VignetteShaderCode = ShaderCode('vignette');

/**
 * A vignette: the edges of each view's rectangle mixed toward a color, round in the rectangle's aspect, faded from the
 * radius outward; the alpha kept (the color mixed premultiplied: a transparent background's edges darkened as its
 * colour is, not made opaque). In the look group after chromatic aberration and grain; once on an accumulated image
 */
export const VignetteEffect: ScreenEffect<VignetteProps> = {
  id: 'vignette',
  param: VignetteParam,
  stage: 'look',
  classes: ['vignette'],
  after: ['fringe', 'grain'],
  order: 20,
  phase: 'output',
  reads: [],
  programs: [VignetteShaderCode],
  isEnabled: (props) => props.name === 'on' && props.params.strength > 0,
  create(ctx) {
    const values: Values<typeof VignetteSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uStrength: ValueCell.create(0.5),
      uRadius: ValueCell.create(0.75),
      uSoftness: ValueCell.create(0.5),
      uColor: ValueCell.create(Vec3()),
    };
    const renderItem = ctx.graphics.createComputeRenderItem(
      'triangles',
      VignetteShaderCode,
      { ...VignetteSchema },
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
          const { strength, radius, softness, color } = props.params;
          ValueCell.updateIfChanged(values.uStrength, strength);
          ValueCell.updateIfChanged(values.uRadius, radius);
          ValueCell.updateIfChanged(values.uSoftness, softness);
          ValueCell.update(values.uColor, Color.toVec3Normalized(values.uColor.ref.value, color));
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'vignette' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
