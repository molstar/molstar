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
import './color-grading.glsl-programs.js';
import './color-grading.wgsl-programs.js';

export const ColorGradingParams = {
  exposure: PD.Numeric(
    0,
    { min: -3, max: 3, step: 0.1 },
    { description: 'Brightness in stops: +1 doubles it', immediateUpdate: true },
  ),
  contrast: PD.Numeric(
    1,
    { min: 0, max: 2, step: 0.05 },
    { description: 'Spread of the tones about mid-grey', immediateUpdate: true },
  ),
  saturation: PD.Numeric(
    1,
    { min: 0, max: 2, step: 0.05 },
    { description: '0 grey, 1 as drawn, above more vivid', immediateUpdate: true },
  ),
  gamma: PD.Numeric(
    1,
    { min: 0.2, max: 3, step: 0.05 },
    { description: 'Above 1 lightens the mid-tones', immediateUpdate: true },
  ),
};

export const ColorGradingParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(ColorGradingParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Color Grading',
    description: 'Exposure, contrast, saturation and gamma of the image',
    hideIf: (p) => p.enabled === false,
  },
);

export type ColorGradingProps = PD.Values<{ v: typeof ColorGradingParam }>['v'];

const ColorGradingSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSizeInv: UniformSpec('v2'),
  // the view's rectangle in uv (`updateBounds`): its reads within it (the bounded reads of both backends)
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** 2^exposure */
  uScale: UniformSpec('f'),
  uContrast: UniformSpec('f'),
  uSaturation: UniformSpec('f'),
  uInvGamma: UniformSpec('f'),
  /** the extended range (`EffectIO.extended`): the light above white kept, not clamped */
  uExtended: UniformSpec('b'),
};

/** The program, by name: its GLSL and WGSL registered by the program modules */
export const ColorGradingShaderCode = ShaderCode('color-grading');

/** Whether `params` change nothing (each at its default): the pass then not drawn, the image's bytes as they were */
function isIdentity(params: PD.Values<typeof ColorGradingParams>) {
  return params.exposure === 0 && params.contrast === 1 && params.saturation === 1 && params.gamma === 1;
}

/**
 * Colour grading: exposure, contrast, saturation and gamma per pixel, on the colour without its alpha (premultiplied
 * again after, the alpha kept), display-referred as the chain is. In the colour group, after tone mapping where one is
 * listed; once on an accumulated image
 */
export const ColorGradingEffect: ScreenEffect<ColorGradingProps> = {
  id: 'colorGrading',
  param: ColorGradingParam,
  stage: 'color',
  classes: ['grade'],
  after: ['tone'],
  order: 0,
  phase: 'output',
  reads: [],
  programs: [ColorGradingShaderCode],
  isEnabled: (props) => props.name === 'on' && !isIdentity(props.params),
  create(ctx) {
    const values: Values<typeof ColorGradingSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uScale: ValueCell.create(1),
      uContrast: ValueCell.create(1),
      uSaturation: ValueCell.create(1),
      uInvGamma: ValueCell.create(1),
      uExtended: ValueCell.create(false),
    };
    const renderItem = ctx.graphics.createComputeRenderItem(
      'triangles',
      ColorGradingShaderCode,
      { ...ColorGradingSchema },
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
          const { exposure, contrast, saturation, gamma } = props.params;
          ValueCell.updateIfChanged(values.uScale, 2 ** exposure);
          ValueCell.updateIfChanged(values.uContrast, contrast);
          ValueCell.updateIfChanged(values.uSaturation, saturation);
          ValueCell.updateIfChanged(values.uInvGamma, 1 / gamma);
          ValueCell.updateIfChanged(values.uExtended, !!io.extended);
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'color-grading' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
