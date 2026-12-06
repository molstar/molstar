/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ludovic Autin <autin@scripps.edu>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type EffectBuilder, updateBounds } from '../effects/effect.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, DefineSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext, RenderPassTarget } from '@molstar/graphics/gl/context';
import type { ClearValues } from '@molstar/graphics/gl/render-state';
import { type Texture, createNullTexture } from '@molstar/graphics/gl/texture';
import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { Viewport } from '../camera/util.js';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { Camera, type ICamera } from '../camera.js';
import type { Sphere3D } from '@molstar/core/math/geometry';
import type { PostprocessingProps } from './postprocessing.js';
import type { PassTargets } from './pass-targets.js';
import { DofParams, type DofProps, getDofSamples } from './params.js';
import { isDofEnabled } from '../effects/params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/dof.glsl-programs.js';
import './programs/dof.wgsl-programs.js';

export { DofParams, type DofProps };

const OpaqueBlack: ClearValues = { color: [0, 0, 0, 1] };
/** scratch for `Camera.getFrame` */
const tmpFrame = Viewport.zero();

export class DofPass {
  static isEnabled(props: PostprocessingProps) {
    return isDofEnabled(props);
  }

  /** the weighted color sums of the rows (`dDofPass` 'horizontal'), with half-float targets only */
  private readonly blurTarget: RenderTarget | undefined;
  private readonly horizontalRenderable: DofRenderable | undefined;
  /** 'vertical' after the rows' sums, else 'single' */
  private readonly renderable: DofRenderable;
  private readonly renderables: DofRenderable[];

  constructor(targets: PassTargets, width: number, height: number) {
    const { graphics } = targets;

    const nullTexture = createNullTexture();
    // the target's size, not the null texture's: `setSize` updates it only when the size changes
    const size = [width, height] as const;
    // the blur separates (its weights are per sample): 2n samples instead of n^2, where the sums of
    // the rows can be kept in half floats
    if (graphics.capabilities.halfFloatRenderTarget) {
      this.blurTarget = targets.createRenderTarget(width, height, 'none', 'fp16', 'nearest');
      this.horizontalRenderable = getDofRenderable(graphics, nullTexture, nullTexture, nullTexture, 'horizontal', size);
      this.renderable = getDofRenderable(graphics, nullTexture, nullTexture, nullTexture, 'vertical', size);
      ValueCell.update(this.renderable.values.tBlur, this.blurTarget.texture);
      this.renderables = [this.horizontalRenderable, this.renderable];
    } else {
      this.renderable = getDofRenderable(graphics, nullTexture, nullTexture, nullTexture, 'single', size);
      this.renderables = [this.renderable];
    }
  }

  getByteCount() {
    return this.blurTarget?.getByteCount() ?? 0;
  }

  setSize(width: number, height: number) {
    const [w, h] = this.renderable.values.uTexSize.ref.value;

    if (width !== w || height !== h) {
      this.blurTarget?.setSize(width, height);
      for (const r of this.renderables) {
        ValueCell.update(r.values.uTexSize, Vec2.set(r.values.uTexSize.ref.value, width, height));
      }
    }
  }

  update(
    camera: ICamera,
    input: Texture,
    depthOpaque: Texture,
    depthTransparent: Texture,
    props: DofProps,
    sphere: Sphere3D,
  ) {
    for (const renderable of this.renderables) {
      this.updateRenderable(renderable, camera, input, depthOpaque, depthTransparent, props, sphere);
    }
  }

  private updateRenderable(
    renderable: DofRenderable,
    camera: ICamera,
    input: Texture,
    depthOpaque: Texture,
    depthTransparent: Texture,
    props: DofProps,
    sphere: Sphere3D,
  ) {
    let needsUpdate = false;
    if (renderable.values.tColor.ref.value !== input) {
      ValueCell.update(renderable.values.tColor, input);
      needsUpdate = true;
    }
    if (renderable.values.tDepthOpaque.ref.value !== depthOpaque) {
      ValueCell.update(renderable.values.tDepthOpaque, depthOpaque);
      needsUpdate = true;
    }
    if (renderable.values.tDepthTransparent.ref.value !== depthTransparent) {
      ValueCell.update(renderable.values.tDepthTransparent, depthTransparent);
      needsUpdate = true;
    }
    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;
    const invProjection = renderable.values.uInvProjection.ref.value;
    Mat4.invert(invProjection, camera.projection);

    const [w, h] = renderable.values.uTexSize.ref.value;
    const v = camera.viewport;

    ValueCell.update(renderable.values.uProjection, camera.projection);
    ValueCell.update(renderable.values.uInvProjection, invProjection);
    ValueCell.update(renderable.values.uMode, props.mode === 'sphere' ? 1 : 0);

    updateBounds(renderable.values.uBounds, v, w, h);

    ValueCell.updateIfChanged(renderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(renderable.values.uFar, camera.far);
    ValueCell.updateIfChanged(renderable.values.dOrthographic, orthographic);

    // by the frame's height (`Camera.getFrame`: a tile's whole frame), not the target's (graphics spec, effects.md §2);
    // uniforms, not a define: they follow the frame's height, and a resize recompiles nothing
    const { samples, spread } = getDofSamples(props.blurReach, Camera.getFrame(tmpFrame, camera).height);
    ValueCell.updateIfChanged(renderable.values.uBlurSamples, samples);
    ValueCell.updateIfChanged(renderable.values.uBlurSpread, spread);

    const worldCenter = props.center === 'scene-center' ? sphere.center : camera.state.target;
    const distance = Vec3.distance(camera.state.position, worldCenter);
    const inFocus = distance + props.inFocus;
    ValueCell.updateIfChanged(renderable.values.uInFocus, inFocus * camera.scale);

    // transform center in view space
    const center = renderable.values.uCenter.ref.value;
    Vec3.transformMat4(center, worldCenter, camera.view);
    ValueCell.update(renderable.values.uCenter, center);

    ValueCell.updateIfChanged(renderable.values.uFocusRange, props.focusRange * camera.scale);

    if (needsUpdate) {
      renderable.update();
    }
  }

  render(b: EffectBuilder, viewport: Viewport, target: RenderPassTarget) {
    const clear = OpaqueBlack;
    if (this.blurTarget && this.horizontalRenderable) {
      b.fullscreen(this.horizontalRenderable, this.blurTarget, viewport, { label: 'dof horizontal', clear });
    }
    b.fullscreen(this.renderable, target, viewport, { label: 'dof', clear });
  }

  dispose() {
    for (const r of this.renderables) r.dispose();
    this.blurTarget?.destroy();
  }
}

//

export const DofSchema = {
  ...QuadSchema,
  tDepthOpaque: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tBlur: TextureSpec('texture', 'rgba', 'fp16', 'nearest', undefined, { usedIf: ['dDofPass_vertical'] }),
  uTexSize: UniformSpec('v2'),
  dDofPass: DefineSpec('string', ['single', 'horizontal', 'vertical']),

  uProjection: { ...UniformSpec('m4'), depthRange: 'projection' as const },
  uInvProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  uCenter: UniformSpec('v3'),
  uMode: UniformSpec('i'),

  dOrthographic: DefineSpec('number'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),

  /** the blur's samples a side (`getDofSamples`), at most `MaxDofSamples`: the shaders' loops' bound */
  uBlurSamples: UniformSpec('i'),
  /** the samples' spacing in pixels */
  uBlurSpread: UniformSpec('f'),
  uInFocus: UniformSpec('f'),
  uFocusRange: UniformSpec('f'),
};

export const DofShaderCode = ShaderCode('dof');
type DofRenderable = ComputeRenderable<Values<typeof DofSchema>>;

function getDofRenderable(
  ctx: GraphicsContext,
  colorTexture: Texture,
  depthTextureOpaque: Texture,
  depthTextureTransparent: Texture,
  pass: 'single' | 'horizontal' | 'vertical',
  [width, height]: readonly [number, number],
): DofRenderable {
  const values: Values<typeof DofSchema> = {
    ...QuadValues,
    tDepthOpaque: ValueCell.create(depthTextureOpaque),
    tDepthTransparent: ValueCell.create(depthTextureTransparent),
    tColor: ValueCell.create(colorTexture),
    tBlur: ValueCell.create(createNullTexture()),
    uTexSize: ValueCell.create(Vec2.create(width, height)),
    dDofPass: ValueCell.create(pass),

    uProjection: ValueCell.create(Mat4.identity()),
    uInvProjection: ValueCell.create(Mat4.identity()),
    uBounds: ValueCell.create(Vec4()),
    uCenter: ValueCell.create(Vec3()),
    uMode: ValueCell.create(0),

    dOrthographic: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),

    uBlurSamples: ValueCell.create(0),
    uBlurSpread: ValueCell.create(1),
    uInFocus: ValueCell.create(20.0),
    uFocusRange: ValueCell.create(20.0),
  };

  const schema = { ...DofSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', DofShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
