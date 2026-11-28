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
// its programs, per backend: a build of one backend stubs the other's module (by the names `*.glsl-programs.ts` and
// `*.wgsl-programs.ts`), an effect without its backend's program unsupported there (`ScreenEffect.programs`)
import './chromatic-aberration.glsl-programs.js';
import './chromatic-aberration.wgsl-programs.js';

export const ChromaticAberrationParams = {
  strength: PD.Numeric(
    1,
    { min: 0, max: 5, step: 0.1 },
    {
      description:
        "How far the red image is enlarged and the blue one shrunk about the view's center, in percent of a pixel's distance from it",
    },
  ),
};

export const ChromaticAberrationParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(ChromaticAberrationParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Chromatic Aberration',
    description: 'The color channels offset radially, as by a lens',
    hideIf: (p) => p.enabled === false,
  },
);

export type ChromaticAberrationProps = PD.Values<{ v: typeof ChromaticAberrationParam }>['v'];

const ChromaticAberrationSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  // the view's rectangle in uv (`updateBounds`): its center the aberration's, its reads within it
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  uStrength: UniformSpec('f'),
};

/** The program, by name: its GLSL and WGSL registered by the program modules */
export const ChromaticAberrationShaderCode = ShaderCode('chromatic-aberration');

/**
 * Lateral chromatic aberration: the red image enlarged about the view's center (its fringe outward), the blue shrunk,
 * the green and alpha as they are. On the composed image (`image` stage), after DOF, once on an accumulated image
 */
export const ChromaticAberrationEffect: ScreenEffect<ChromaticAberrationProps> = {
  id: 'chromaticAberration',
  param: ChromaticAberrationParam,
  stage: 'look',
  classes: ['fringe'],
  order: 10,
  phase: 'output',
  reads: [],
  programs: [ChromaticAberrationShaderCode],
  isEnabled: (props) => props.name === 'on' && props.params.strength > 0,
  create(ctx) {
    const values: Values<typeof ChromaticAberrationSchema> = {
      ...QuadValues,
      tColor: ValueCell.create(ctx.input),
      uTexSizeInv: ValueCell.create(Vec2.create(1 / ctx.width, 1 / ctx.height)),
      uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
      uStrength: ValueCell.create(0.01),
    };
    const renderItem = ctx.graphics.createComputeRenderItem(
      'triangles',
      ChromaticAberrationShaderCode,
      { ...ChromaticAberrationSchema },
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
          ValueCell.updateIfChanged(values.uStrength, props.params.strength / 100);
          updateBounds(values.uBounds, io.viewport, io.input.getWidth(), io.input.getHeight());
        }
        b.fullscreen(renderable, io.output, io.viewport, { label: 'chromatic-aberration' });
      },
      setSize(width, height) {
        ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
      },
      getByteCount: () => 0,
      dispose: () => renderable.dispose(),
    };
  },
};
