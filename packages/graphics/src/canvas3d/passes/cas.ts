/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type EffectBuilder, updateBounds } from '../effects/effect.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { DefineSpec, TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext, RenderPassTarget } from '@molstar/graphics/gl/context';
import type { Texture } from '@molstar/graphics/gl/texture';
import { Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import type { Viewport } from '../camera/util.js';
import { CasParams, type CasProps } from './params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/cas.glsl-programs.js';
import './programs/cas.wgsl-programs.js';

export { CasParams, type CasProps };

export class CasPass {
  private readonly renderable: CasRenderable;

  constructor(graphics: GraphicsContext, input: Texture) {
    this.renderable = getCasRenderable(graphics, input);
  }

  setSize(width: number, height: number) {
    ValueCell.update(
      this.renderable.values.uTexSizeInv,
      Vec2.set(this.renderable.values.uTexSizeInv.ref.value, 1 / width, 1 / height),
    );
  }

  update(input: Texture, props: CasProps) {
    const { values } = this.renderable;
    const { sharpness, denoise } = props;

    let needsUpdate = false;

    if (values.tColor.ref.value !== input) {
      ValueCell.update(this.renderable.values.tColor, input);
      needsUpdate = true;
    }

    ValueCell.updateIfChanged(values.uSharpness, 2 - 2 * Math.pow(sharpness, 0.25));

    if (values.dDenoise.ref.value !== denoise) needsUpdate = true;
    ValueCell.updateIfChanged(values.dDenoise, denoise);

    if (needsUpdate) {
      this.renderable.update();
    }
  }

  render(b: EffectBuilder, viewport: Viewport, target: RenderPassTarget) {
    const { tColor, uBounds } = this.renderable.values;
    if (b.drawing) updateBounds(uBounds, viewport, tColor.ref.value.getWidth(), tColor.ref.value.getHeight());
    b.fullscreen(this.renderable, target, viewport, { label: 'cas', clear: { color: [0, 0, 0, 1] } });
  }

  dispose() {
    this.renderable.dispose();
  }
}

//

export const CasSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  uTexSizeInv: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },

  uSharpness: UniformSpec('f'),
  dDenoise: DefineSpec('boolean'),
};
export const CasShaderCode = ShaderCode('cas');
type CasRenderable = ComputeRenderable<Values<typeof CasSchema>>;

function getCasRenderable(ctx: GraphicsContext, colorTexture: Texture): CasRenderable {
  const width = colorTexture.getWidth();
  const height = colorTexture.getHeight();

  const values: Values<typeof CasSchema> = {
    ...QuadValues,
    tColor: ValueCell.create(colorTexture),
    uTexSizeInv: ValueCell.create(Vec2.create(1 / width, 1 / height)),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),

    uSharpness: ValueCell.create(0.5),
    dDenoise: ValueCell.create(true),
  };

  const schema = { ...CasSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', CasShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
