/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import { Vec2 } from '@molstar/core/math/linear-algebra';
import type { GraphicsContext, RenderPassTarget } from '@molstar/graphics/gl/context';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import type { Scene } from '@molstar/graphics/gl/scene';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { createNullTexture, type Texture } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../camera.js';
import type { PassBuilder } from './pass-builder.js';
import type { PassTargets } from './pass-targets.js';
import type { TransparencyMode } from './draw.js';
import { WboitPass } from './wboit.js';
import { ReducedCamera, reducedSize } from './reduced-camera.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/volume.glsl-programs.js';
import './programs/volume.wgsl-programs.js';

export const VolumeCompositeSchema = {
  ...QuadSchema,
  tVolume: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uTexSize: UniformSpec('v2'),
  /** the target's size, `ceil(uTexSize · uVolumeScale)` texels (`reducedSize`): the last in part */
  uVolumeSize: UniformSpec('v2'),
  /** texels a pixel: the frame's grid, a texel exactly `1 / scale` pixels */
  uVolumeScale: UniformSpec('f'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uIsOrtho: UniformSpec('f'),
};
export const VolumeCompositeShaderCode = ShaderCode('volume-composite');
type VolumeCompositeRenderable = ComputeRenderable<Values<typeof VolumeCompositeSchema>>;

function createVolumeCompositeRenderable(graphics: GraphicsContext, volume: Texture): VolumeCompositeRenderable {
  const values: Values<typeof VolumeCompositeSchema> = {
    ...QuadValues,
    tVolume: ValueCell.create(volume),
    tDepth: ValueCell.create(createNullTexture()),
    uTexSize: ValueCell.create(Vec2()),
    uVolumeSize: ValueCell.create(Vec2()),
    uVolumeScale: ValueCell.create(1),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uIsOrtho: ValueCell.create(0),
  };
  const schema = { ...VolumeCompositeSchema };
  const renderItem = graphics.createComputeRenderItem('triangles', VolumeCompositeShaderCode, schema, values);
  return createComputeRenderable(renderItem, values);
}

/**
 * Direct volumes at a lower resolution than the target (`scale`), composited onto it with depth-aware upsampling
 * (`volume-composite`): rays per pixel are their cost, and volumes are smooth
 */
export class VolumePass {
  private readonly target: RenderTarget;
  private readonly composite: VolumeCompositeRenderable;
  /** weighted blended transparency at the lower resolution: volumes are drawn as in the `wboit` mode */
  private readonly wboit: WboitPass;
  private readonly camera = new ReducedCamera();
  /** the targets' texels from their bottom-left (WebGL) */
  private readonly fromBottom: boolean;
  private width = 0;
  private height = 0;
  private scale = 1;

  constructor(targets: PassTargets) {
    this.target = targets.createRenderTarget(1, 1, 'none', 'uint8', 'nearest', 'rgba');
    this.composite = createVolumeCompositeRenderable(targets.graphics, this.target.texture);
    this.wboit = new WboitPass(targets, 1, 1);
    this.fromBottom = targets.graphics.capabilities.backend !== 'webgpu';
  }

  /** Whether volumes are drawn by this pass: below the full resolution, and with a depth texture to upsample with */
  static isEnabled(scale: number, packedDepth: boolean) {
    return scale < 1 && !packedDepth;
  }

  getByteCount() {
    return this.target.getByteCount() + this.wboit.getByteCount();
  }

  dispose() {
    this.composite.dispose();
    this.target.destroy();
    this.wboit.dispose();
  }

  private setSize(width: number, height: number, scale: number) {
    if (width === this.width && height === this.height && scale === this.scale) return;
    this.width = width;
    this.height = height;
    this.scale = scale;
    const w = reducedSize(width, scale);
    const h = reducedSize(height, scale);
    this.target.setSize(w, h);
    if (this.wboit.supported) this.wboit.setSize(w, h);
    const { values } = this.composite;
    ValueCell.update(values.uTexSize, Vec2.set(values.uTexSize.ref.value, width, height));
    ValueCell.update(values.uVolumeSize, Vec2.set(values.uVolumeSize.ref.value, w, h));
    ValueCell.updateIfChanged(values.uVolumeScale, scale);
  }

  /**
   * Draws the volumes of `scene` at `scale` of `out`'s size, as `transparency` draws them at the full size (weighted
   * blended in the `wboit` mode, the volume pass otherwise), and composites them onto `out` (premultiplied); the opaque
   * depth (`depthTexture`, as large as `out`) must not be attached to `out`
   */
  render(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    depthTexture: Texture,
    out: RenderTarget,
    scale: number,
    transparency: TransparencyMode,
    /** what the composite begins: `out`, or attachments naming its texture with another depth */
    outPass: RenderPassTarget = out,
  ) {
    const width = out.getWidth();
    const height = out.getHeight();
    this.setSize(width, height, scale);
    // of `out`'s type: in linear light or above 1 as the image it is composited onto (8-bit linear bands in the darks)
    b.setType(this.target, b.typeOf(out));
    const { x, y, width: vw, height: vh } = camera.viewport;
    // the frame's texels exactly `1 / scale` pixels: the viewport rounded out to whole texels, never past the target
    // (Safari rejects such viewports), the projection mapping onto the frame's grid
    const reduced = this.camera.set(
      camera,
      scale,
      height,
      this.target.getWidth(),
      this.target.getHeight(),
      this.fromBottom,
    );

    const viewport = () => {
      // the volume shader reads the opaque depth at its fragment's position over the drawing buffer size: the frame's
      // grid, so that a texel reads the pixels it covers
      renderer.setDrawingBufferSize(width * scale, height * scale);
      const v = reduced.targetViewport;
      renderer.setViewport(v.x, v.y, v.width, v.height);
    };

    if (transparency === 'wboit' && this.wboit.supported) {
      this.wboit.bind(b);
      if (b.drawing) viewport();
      b.renderer({ name: 'wboitTransparent' }, scene.volumes, () =>
        renderer.renderWboitTransparent(scene.volumes, reduced, depthTexture),
      );
      // evaluated over transparent black: a premultiplied layer
      b.begin(this.target, { label: 'volume', clear: { color: [0, 0, 0, 0] } });
      this.wboit.render(b);
    } else {
      b.begin(this.target, { label: 'volume', clear: { color: [0, 0, 0, 0] } });
      if (b.drawing) viewport();
      b.renderer({ name: 'volume' }, scene.volumes, () => renderer.renderVolume(scene.volumes, reduced, depthTexture));
    }

    const { values } = this.composite;
    ValueCell.update(values.tDepth, depthTexture);
    ValueCell.updateIfChanged(values.uNear, camera.near);
    ValueCell.updateIfChanged(values.uFar, camera.far);
    ValueCell.updateIfChanged(values.uIsOrtho, camera.state.mode === 'orthographic' ? 1 : 0);
    this.composite.update();

    b.begin(outPass, { label: 'volume composite' });
    if (b.drawing) {
      renderer.setDrawingBufferSize(width, height);
      renderer.setViewport(x, y, vw, vh);
    }
    b.quad(this.composite, RenderState.Premultiplied);
  }
}
