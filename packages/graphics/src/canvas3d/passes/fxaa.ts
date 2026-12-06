/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type EffectBuilder, updateBounds } from '../effects/effect.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, DefineSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext, RenderPassTarget } from '@molstar/graphics/gl/context';
import type { Texture } from '@molstar/graphics/gl/texture';
import { Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import type { Viewport } from '../camera/util.js';
import { FxaaParams, type FxaaProps } from './params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/fxaa.glsl-programs.js';
import './programs/fxaa.wgsl-programs.js';

export { FxaaParams, type FxaaProps };

/**
 * How far FXAA's search of an edge's ends reaches along it in `iterations` steps, in pixels: its steps' lengths as the
 * shaders' `quality` table gives them (1 five times, 1.5, 2 four times, 4, then 8)
 */
export function getFxaaSearchLength(iterations: number) {
  let length = 0;
  for (let i = 0; i < iterations; ++i) length += i < 5 ? 1 : i === 5 ? 1.5 : i < 10 ? 2 : i < 11 ? 4 : 8;
  return length;
}

export class FxaaPass {
  private readonly renderable: FxaaRenderable;

  constructor(graphics: GraphicsContext, input: Texture) {
    this.renderable = getFxaaRenderable(graphics, input);
  }

  setSize(width: number, height: number) {
    ValueCell.update(
      this.renderable.values.uTexSizeInv,
      Vec2.set(this.renderable.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
    );
  }

  update(input: Texture, props: FxaaProps) {
    const { values } = this.renderable;
    const { edgeThresholdMin, edgeThresholdMax, iterations, subpixelQuality } = props;

    let needsUpdate = false;

    if (values.tColor.ref.value !== input) {
      ValueCell.update(this.renderable.values.tColor, input);
      needsUpdate = true;
    }

    if (values.dEdgeThresholdMin.ref.value !== edgeThresholdMin) needsUpdate = true;
    ValueCell.updateIfChanged(values.dEdgeThresholdMin, edgeThresholdMin);

    if (values.dEdgeThresholdMax.ref.value !== edgeThresholdMax) needsUpdate = true;
    ValueCell.updateIfChanged(values.dEdgeThresholdMax, edgeThresholdMax);

    if (values.dIterations.ref.value !== iterations) needsUpdate = true;
    ValueCell.updateIfChanged(values.dIterations, iterations);

    if (values.dSubpixelQuality.ref.value !== subpixelQuality) needsUpdate = true;
    ValueCell.updateIfChanged(values.dSubpixelQuality, subpixelQuality);

    if (needsUpdate) {
      this.renderable.update();
    }
  }

  render(b: EffectBuilder, viewport: Viewport, target: RenderPassTarget) {
    const { tColor, uBounds } = this.renderable.values;
    if (b.drawing) updateBounds(uBounds, viewport, tColor.ref.value.getWidth(), tColor.ref.value.getHeight());
    b.fullscreen(this.renderable, target, viewport, { label: 'fxaa', clear: { color: [0, 0, 0, 1] } });
  }

  dispose() {
    this.renderable.dispose();
  }
}

//

export const FxaaSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },

  dEdgeThresholdMin: DefineSpec('number'),
  dEdgeThresholdMax: DefineSpec('number'),
  dIterations: DefineSpec('number'),
  dSubpixelQuality: DefineSpec('number'),
};
export const FxaaShaderCode = ShaderCode('fxaa');
type FxaaRenderable = ComputeRenderable<Values<typeof FxaaSchema>>;

function getFxaaRenderable(ctx: GraphicsContext, colorTexture: Texture): FxaaRenderable {
  const width = colorTexture.getWidth();
  const height = colorTexture.getHeight();

  const values: Values<typeof FxaaSchema> = {
    ...QuadValues,
    tColor: ValueCell.create(colorTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),

    dEdgeThresholdMin: ValueCell.create(0.0312),
    dEdgeThresholdMax: ValueCell.create(0.125),
    dIterations: ValueCell.create(12),
    dSubpixelQuality: ValueCell.create(0.3),
  };

  const schema = { ...FxaaSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', FxaaShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
