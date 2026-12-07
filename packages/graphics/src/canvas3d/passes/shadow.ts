/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import type { PassBuilder } from './pass-builder.js';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import {
  TextureSpec,
  type Values,
  UniformSpec,
  DefineSpec,
  MaxLightCount,
} from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { Texture } from '@molstar/graphics/gl/texture';
import { ValueCell } from '@molstar/core/util';
import { createComputeRenderable, type ComputeRenderable } from '@molstar/graphics/gl/renderable';
import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { Camera, type ICamera } from '../camera.js';
import { Viewport } from '../camera/util.js';
import { getTransformedLightDirection, type Light } from '@molstar/graphics/gl/renderer';
import type { PostprocessingProps } from './postprocessing.js';
import type { PassTargets } from './pass-targets.js';
import { type FrameContext, setFrameBounds } from './frame-context.js';
import { ShadowParams, type ShadowProps } from './params.js';
import { isShadowEnabled } from '../effects/params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/shadow.glsl-programs.js';
import './programs/shadow.wgsl-programs.js';

export { ShadowParams, type ShadowProps };

export class ShadowPass {
  readonly graphics: GraphicsContext;
  static isEnabled(props: PostprocessingProps) {
    return isShadowEnabled(props);
  }

  readonly target: RenderTarget;
  private readonly renderable: ShadowsRenderable;
  /** bound where no context is (every slot bound on WebGPU): the context depth's format, a texel */
  private readonly contextPlaceholder: RenderTarget;
  /** the context of the image a tile or the whole frame is rendered for (`DrawPass.frameContext`), read in `update` */
  frameContext: FrameContext | undefined = undefined;

  private invProjection = Mat4.identity();
  private invHeadRotation = Mat4.identity();

  constructor(targets: PassTargets, width: number, height: number, depthTextureOpaque: Texture) {
    const graphics = (this.graphics = targets.graphics);
    this.target = targets.createRenderTarget(width, height, 'none');
    this.contextPlaceholder = graphics.capabilities.floatRenderTarget
      ? targets.createRenderTarget(1, 1, 'none', 'float32', 'nearest', 'r')
      : targets.createRenderTarget(1, 1, 'none', 'uint8', 'nearest', 'rgba');
    this.renderable = getShadowsRenderable(graphics, depthTextureOpaque, this.contextPlaceholder.texture);
  }

  getByteCount() {
    return this.target.getByteCount();
  }

  /** Frees its program and its target (not the depth it reads) */
  dispose() {
    this.renderable.dispose();
    this.target.destroy();
    this.contextPlaceholder.destroy();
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

  update(camera: ICamera, light: Light, ambientColor: Vec3, props: ShadowProps) {
    let needsUpdateShadows = false;

    const orthographic = camera.state.mode === 'orthographic' ? 1 : 0;

    const [w, h] = this.renderable.values.uTexSize.ref.value;
    const v = camera.viewport;

    ValueCell.update(this.renderable.values.uProjection, camera.projection);
    ValueCell.update(this.renderable.values.uInvProjection, Mat4.invert(this.invProjection, camera.projection));

    Vec4.set(this.renderable.values.uBounds.ref.value, v.x / w, v.y / h, (v.x + v.width) / w, (v.y + v.height) / h);
    ValueCell.update(this.renderable.values.uBounds, this.renderable.values.uBounds.ref.value);
    // the frame the viewport is a tile of (`Camera.getFrame`; the viewport where it is none): the fade at its edges
    const f = Camera.getFrame(tmpFrame, camera);
    const fb = this.renderable.values.uFrameBounds;
    ValueCell.update(fb, Vec4.set(fb.ref.value, f.x / w, f.y / h, (f.x + f.width) / w, (f.y + f.height) / h));
    // an image with its frame's context: a ray past the tile reads its depth, within the frame and its guard band; an
    // image rendered past the frame's edges (`Camera.Crop`'s band) reads there; the fade at the edges of what is read,
    // else of the frame
    const crop = camera.crop;
    const context = crop?.enabled && this.frameContext?.rendered ? this.frameContext : undefined;
    const guard = crop?.enabled ? Math.max(context?.guard ?? 0, crop.band ?? 0) : 0;
    const rb = this.renderable.values.uReadBounds;
    ValueCell.update(
      rb,
      crop?.enabled && guard > 0
        ? setFrameBounds(rb.ref.value, crop, w, h, guard)
        : Vec4.copy(rb.ref.value, fb.ref.value),
    );
    if (this.renderable.values.dFrameContext.ref.value !== !!context) {
      ValueCell.update(this.renderable.values.dFrameContext, !!context);
      needsUpdateShadows = true;
    }
    if (context) {
      if (this.renderable.values.tContextDepth.ref.value !== context.depth) {
        ValueCell.update(this.renderable.values.tContextDepth, context.depth);
        needsUpdateShadows = true;
      }
      if (this.renderable.values.dPackedContextDepth.ref.value !== context.packedLevels) {
        ValueCell.update(this.renderable.values.dPackedContextDepth, context.packedLevels);
        needsUpdateShadows = true;
      }
      ValueCell.update(
        this.renderable.values.uContextUv,
        Vec4.set(this.renderable.values.uContextUv.ref.value, ...context.uv),
      );
    } else if (this.renderable.values.tContextDepth.ref.value !== this.contextPlaceholder.texture) {
      ValueCell.update(this.renderable.values.tContextDepth, this.contextPlaceholder.texture);
      needsUpdateShadows = true;
    }

    ValueCell.updateIfChanged(this.renderable.values.uNear, camera.near);
    ValueCell.updateIfChanged(this.renderable.values.uFar, camera.far);
    if (this.renderable.values.dOrthographic.ref.value !== orthographic) {
      ValueCell.update(this.renderable.values.dOrthographic, orthographic);
      needsUpdateShadows = true;
    }

    ValueCell.updateIfChanged(this.renderable.values.uMaxDistance, props.maxDistance * camera.scale);
    ValueCell.updateIfChanged(this.renderable.values.uTolerance, props.tolerance * camera.scale);
    if (this.renderable.values.dSteps.ref.value !== props.steps) {
      ValueCell.update(this.renderable.values.dSteps, props.steps);
      needsUpdateShadows = true;
    }

    const hasHeadRotation = !Mat4.isZero(camera.headRotation);
    if (hasHeadRotation) {
      ValueCell.update(
        this.renderable.values.uLightDirection,
        getTransformedLightDirection(light, Mat4.invert(this.invHeadRotation, camera.headRotation)),
      );
    } else {
      ValueCell.update(this.renderable.values.uLightDirection, light.direction);
    }
    ValueCell.update(this.renderable.values.uLightColor, light.color);
    if (this.renderable.values.dLightCount.ref.value !== light.count) {
      ValueCell.update(this.renderable.values.dLightCount, light.count);
      needsUpdateShadows = true;
    }
    ValueCell.update(this.renderable.values.uAmbientColor, ambientColor);

    if (needsUpdateShadows) {
      this.renderable.update();
    }
  }

  render(b: PassBuilder) {
    b.begin(this.target, { label: 'shadows' });
    b.quad(this.renderable, RenderState.Default);
  }
}

const tmpFrame = Viewport.zero();

export const ShadowsSchema = {
  ...QuadSchema,
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSize: UniformSpec('v2'),

  uProjection: { ...UniformSpec('m4'), depthRange: 'projection' as const },
  uInvProjection: { ...UniformSpec('m4'), depthRange: 'inverse' as const },
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the frame the viewport is part of (a tile's whole frame, else `uBounds`), in uv of the target */
  uFrameBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** what the rays read: the frame, and its guard band with a context (`FrameContext.guard`); the screen fade's */
  uReadBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** the context of an image (`FrameContext`): a ray past the tile reads its depth, at the frame's uv mapped */
  dFrameContext: DefineSpec('boolean'),
  tContextDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** the context's depth packed RGBA (`FrameContext.packedLevels`), else float (red) */
  dPackedContextDepth: DefineSpec('boolean'),
  /** what the frame's uv maps to the context's by: `uv * xy + zw` (`FrameContext.uv`) */
  uContextUv: UniformSpec('v4'),

  dOrthographic: DefineSpec('number'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),

  dSteps: DefineSpec('number'),
  uMaxDistance: UniformSpec('f'),
  uTolerance: UniformSpec('f'),

  uLightDirection: UniformSpec('v3[]', undefined, undefined, MaxLightCount, 'dLightCount'),
  uLightColor: UniformSpec('v3[]', undefined, undefined, MaxLightCount, 'dLightCount'),
  dLightCount: DefineSpec('number'),
  uAmbientColor: UniformSpec('v3'),
};
export const ShadowsShaderCode = ShaderCode('shadows');
type ShadowsRenderable = ComputeRenderable<Values<typeof ShadowsSchema>>;

function getShadowsRenderable(ctx: GraphicsContext, depthTexture: Texture, contextDepth: Texture): ShadowsRenderable {
  const width = depthTexture.getWidth();
  const height = depthTexture.getHeight();

  const values: Values<typeof ShadowsSchema> = {
    ...QuadValues,
    tDepth: ValueCell.create(depthTexture),
    uTexSize: ValueCell.create(Vec2.create(width, height)),

    uProjection: ValueCell.create(Mat4.identity()),
    uInvProjection: ValueCell.create(Mat4.identity()),
    uBounds: ValueCell.create(Vec4()),
    uFrameBounds: ValueCell.create(Vec4()),
    uReadBounds: ValueCell.create(Vec4()),
    dFrameContext: ValueCell.create(false),
    tContextDepth: ValueCell.create(contextDepth),
    dPackedContextDepth: ValueCell.create(false),
    uContextUv: ValueCell.create(Vec4.create(1, 1, 0, 0)),

    dOrthographic: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),

    dSteps: ValueCell.create(1),
    uMaxDistance: ValueCell.create(3.0),
    uTolerance: ValueCell.create(1.0),

    uLightDirection: ValueCell.create([]),
    uLightColor: ValueCell.create([]),
    dLightCount: ValueCell.create(0),
    uAmbientColor: ValueCell.create(Vec3()),
  };

  const schema = { ...ShadowsSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', ShadowsShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}
