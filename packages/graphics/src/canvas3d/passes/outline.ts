/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { updateBounds } from '../effects/effect.js';
import type { PassBuilder } from './pass-builder.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { TextureSpec, type Values, UniformSpec, DefineSpec } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { Texture } from '@molstar/graphics/gl/texture';
import { ValueCell } from '@molstar/core/util';
import { createComputeRenderable, type ComputeRenderable } from '@molstar/graphics/gl/renderable';
import { Mat4, Vec2, Vec4 } from '@molstar/core/math/linear-algebra';
import { getTargetProjection, Viewport } from '../camera/util.js';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { Camera, type ICamera } from '../camera.js';
import type { PostprocessingProps } from './postprocessing.js';
import type { PassTargets } from './pass-targets.js';
import { getOutlineRadius, OutlineParams, type OutlineProps } from './params.js';
import { isOutlineEnabled } from '../effects/params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/outline.glsl-programs.js';
import './programs/outline.wgsl-programs.js';

export { OutlineParams, type OutlineProps };

/** scratch for `Camera.getFrame` */
const tmpFrame = Viewport.zero();
/** scratch for `getTargetProjection` */
const tmpProjection = Mat4();

export class OutlinePass {
  static isEnabled(props: PostprocessingProps) {
    return isOutlineEnabled(props);
  }

  readonly target: RenderTarget;
  private readonly renderable: OutlinesRenderable;

  constructor(
    targets: PassTargets,
    width: number,
    height: number,
    depthTextureTransparent: Texture,
    depthTextureOpaque: Texture,
  ) {
    const { graphics } = targets;
    this.target = targets.createRenderTarget(width, height, 'none');
    this.renderable = getOutlinesRenderable(graphics, depthTextureOpaque, depthTextureTransparent, true);
  }

  getByteCount() {
    return this.target.getByteCount();
  }

  /** Frees its program and its target (not the depths it reads) */
  dispose() {
    this.renderable.dispose();
    this.target.destroy();
  }

  setSize(width: number, height: number) {
    const [w, h] = this.renderable.values.uTexSize.ref.value;
    if (width !== w || height !== h) {
      this.target.setSize(width, height);
      ValueCell.update(
        this.renderable.values.uTexSize,
        Vec2.set(this.renderable.values.uTexSize.ref.value, width, height),
      );
    }
  }

  update(camera: ICamera, props: OutlineProps, depthTextureTransparent: Texture, depthTextureOpaque: Texture) {
    let needsUpdate = false;

    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;

    const [w, h] = this.renderable.values.uTexSize.ref.value;
    // onto the target, not onto the view's part of it: the shaders go by the target's uv (graphics spec, effects.md §5)
    const projection = getTargetProjection(tmpProjection, camera.projection, camera.viewport, w, h);
    const invProjection = Mat4.invert(this.renderable.values.uInvProjection.ref.value, projection);

    const transparentOutline = props.includeTransparent ?? true;
    // by the frame's height (`Camera.getFrame`: a tile's whole frame), not the target's (graphics spec, effects.md §2)
    const frameHeight = Camera.getFrame(tmpFrame, camera).height;
    const outlineRadius = getOutlineRadius(props.width, frameHeight);
    // the gap in pixels' widths at its depth (the shaders' unit): the image's height at that depth is `frameHeight` of them
    const outlineThreshold = props.depthGap * frameHeight;

    ValueCell.updateIfChanged(this.renderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.renderable.values.uFar, camera.far);
    ValueCell.update(this.renderable.values.uInvProjection, invProjection);
    // the depth read within the view (stereo's eyes share the targets)
    updateBounds(this.renderable.values.uBounds, camera.viewport, w, h);
    if (this.renderable.values.dTransparentOutline.ref.value !== transparentOutline) {
      needsUpdate = true;
      ValueCell.update(this.renderable.values.dTransparentOutline, transparentOutline);
    }
    if (this.renderable.values.dOrthographic.ref.value !== orthographic) {
      needsUpdate = true;
      ValueCell.update(this.renderable.values.dOrthographic, orthographic);
    }
    ValueCell.updateIfChanged(this.renderable.values.uOutlineThreshold, outlineThreshold);

    if (this.renderable.values.tDepthTransparent.ref.value !== depthTextureTransparent) {
      needsUpdate = true;
      ValueCell.update(this.renderable.values.tDepthTransparent, depthTextureTransparent);
    }
    if (this.renderable.values.tDepthOpaque.ref.value !== depthTextureOpaque) {
      needsUpdate = true;
      ValueCell.update(this.renderable.values.tDepthOpaque, depthTextureOpaque);
    }

    if (needsUpdate) {
      this.renderable.update();
    }

    return { transparentOutline, outlineRadius };
  }

  render(b: PassBuilder) {
    b.begin(this.target, { label: 'outlines' });
    b.quad(this.renderable, RenderState.Default);
  }
}

export const OutlinesSchema = {
  ...QuadSchema,
  tDepthOpaque: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSize: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },

  dOrthographic: DefineSpec('number'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uInvProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },

  uOutlineThreshold: UniformSpec('f'),
  dTransparentOutline: DefineSpec('boolean'),
};
export const OutlinesShaderCode = ShaderCode('outlines');
export type OutlinesRenderable = ComputeRenderable<Values<typeof OutlinesSchema>>;

export function getOutlinesRenderable(
  ctx: GraphicsContext,
  depthTextureOpaque: Texture,
  depthTextureTransparent: Texture,
  transparentOutline: boolean,
): OutlinesRenderable {
  const width = depthTextureOpaque.getWidth();
  const height = depthTextureOpaque.getHeight();

  const values: Values<typeof OutlinesSchema> = {
    ...QuadValues,
    tDepthOpaque: ValueCell.create(depthTextureOpaque),
    tDepthTransparent: ValueCell.create(depthTextureTransparent),
    uTexSize: ValueCell.create(Vec2.create(width, height)),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),

    dOrthographic: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uInvProjection: ValueCell.create(Mat4.identity()),

    uOutlineThreshold: ValueCell.create(0.33),
    dTransparentOutline: ValueCell.create(transparentOutline),
  };

  const schema = { ...OutlinesSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', OutlinesShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
