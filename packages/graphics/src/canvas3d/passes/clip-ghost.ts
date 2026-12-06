/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { DefineSpec, TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { type ColorSpace, colorToVec3, type Renderer } from '@molstar/graphics/gl/renderer';
import type { Scene } from '@molstar/graphics/gl/scene';
import { Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import type { ICamera } from '../camera.js';
import type { PassBuilder } from './pass-builder.js';
import { ImageTiles } from './image-tiles.js';
import type { PassTargets } from './pass-targets.js';
import { ReducedCamera, reducedSize } from './reduced-camera.js';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import { ClipGhostParams, ClipGhostOptionParams, type ClipGhostProps, type ClipGhostOption } from './params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/clip-ghost.glsl-programs.js';
import './programs/clip-ghost.wgsl-programs.js';

export { ClipGhostParams, ClipGhostOptionParams, type ClipGhostProps, type ClipGhostOption };

/** Of the ghost's distance in view space: a neighbor farther apart than this is across an edge */
const EdgeDistance = 0.05;

/**
 * What the clip objects remove, drawn as a ghost over the image: the removed parts' depth at a lower resolution (the
 * renderer's ghost pass, `Renderer.renderClipGhost`: the clip test inverted), then a tint and its edges where it is
 * nearer than the scene (`composite`), as the marking pass reads the scene's depth
 */
export class ClipGhostPass {
  /** packed depth of the ghost (`depth` variant), cleared to 0.0 (the far plane) where nothing is removed */
  readonly target: RenderTarget;
  private readonly renderable: ClipGhostRenderable;
  /**
   * the image's color alone (`colorTexture`, the target's of the last composite): the depths the composite reads are
   * not attached, as the image's target may have its opaque depth
   */
  /** the composite's target: the caller's color (`colorTexture`) with the pass's own depth, where it has one */
  private readonly compositeTarget: RenderPassAttachments;
  private colorTexture: Texture | undefined;
  private width: number;
  private height: number;
  private scale = ClipGhostParams.resolution.defaultValue;
  private readonly camera = new ReducedCamera();
  /** the target's texels from its bottom-left (WebGL) */
  private readonly fromBottom: boolean;

  /**
   * whether `option` is on and an object of `scene` has a ghost: clip objects, not opted out (`clipGhost`); a scene
   * planned against (`Canvas3D`'s precompile, its groups counts only) may have one
   */
  static isEnabled(option: ClipGhostOption, scene: Scene) {
    if (option.name !== 'on') return false;
    const { renderables } = scene.primitives;
    for (let i = 0, il = renderables.length; i < il; ++i) {
      const r = renderables[i];
      if (!r) return true;
      if (!r.state.visible || r.state.disposed) continue;
      const values = r.values as { dClipObjects?: ValueCell<boolean>; clipGhost?: ValueCell<boolean> };
      if (values.dClipObjects?.ref.value && values.clipGhost?.ref.value !== false) return true;
    }
    return false;
  }

  constructor(
    private readonly graphics: GraphicsContext,
    targets: PassTargets,
    width: number,
    height: number,
    depth: Texture,
  ) {
    this.width = width;
    this.height = height;
    const [w, h] = this.getTargetSize();
    this.target = targets.createRenderTarget(w, h, 'depth-stencil', 'uint8', 'nearest');
    this.renderable = getClipGhostRenderable(graphics, this.target.texture, depth);
    this.compositeTarget = createRenderPassAttachments(graphics.resources, []);
    this.fromBottom = graphics.capabilities.backend !== 'webgpu';
  }

  private getTargetSize() {
    return [reducedSize(this.width, this.scale), reducedSize(this.height, this.scale)];
  }

  getByteCount() {
    return this.target.getByteCount();
  }

  setSize(width: number, height: number) {
    if (width === this.width && height === this.height) return;
    this.width = width;
    this.height = height;
    const [w, h] = this.getTargetSize();
    this.target.setSize(w, h);
  }

  private setScale(scale: number) {
    if (scale === this.scale) return;
    this.scale = scale;
    const [w, h] = this.getTargetSize();
    this.target.setSize(w, h);
  }

  /** the ghost's depth of `scene` as `camera` sees it, at `props.resolution` (a power of two, `ImageTiles.reducedScale`) */
  render(b: PassBuilder, renderer: Renderer, camera: ICamera, scene: Scene, props: ClipGhostProps) {
    // resized when drawn only: a plan (`Canvas3D.prepare` with other props) leaves the target, which the illumination's
    // later iterations composite, as drawn
    const scale = ImageTiles.reducedScale(props.resolution);
    if (b.drawing) this.setScale(scale);
    const s = b.drawing ? this.scale : scale;
    b.begin(this.target, { label: 'clip ghost' });
    const { x, y, width, height } = camera.viewport;
    // the frame's texels exactly `1 / scale` pixels: the viewport rounded out to whole texels, never past the target,
    // the projection mapping onto the frame's grid
    const reduced = this.camera.set(
      camera,
      s,
      this.height,
      this.target.getWidth(),
      this.target.getHeight(),
      this.fromBottom,
    );
    if (b.drawing) {
      const v = reduced.targetViewport;
      renderer.setViewport(v.x, v.y, v.width, v.height);
      renderer.clearDepth(true);
    }
    b.renderer({ name: 'clipGhost' }, scene.primitives, () => renderer.renderClipGhost(scene.primitives, reduced, s));
    if (b.drawing) renderer.setViewport(x, y, width, height);
  }

  /**
   * The ghost over `target` (the image, of the drawing buffer's size) in `camera`'s viewport, where it is nearer than
   * `depth` (the scene's opaque depth, packed: `packedDepth`) and, if given, the front layer of `transparentDepth`
   * where less transparent than `transparentThreshold`
   */
  composite(
    b: PassBuilder,
    target: RenderTarget,
    camera: ICamera,
    depth: Texture,
    packedDepth: boolean,
    transparentDepth: Texture | null,
    transparentThreshold: number,
    props: ClipGhostProps,
    /** the space the scene is in (`RendererProps.colorSpace`): the ghost's colour decoded where linear */
    colorSpace: ColorSpace = 'display',
  ) {
    const { values } = this.renderable;
    let changed = false;
    if (values.tDepth.ref.value !== depth) {
      ValueCell.update(values.tDepth, depth);
      changed = true;
    }
    if (values.dPackedDepth.ref.value !== packedDepth) {
      ValueCell.update(values.dPackedDepth, packedDepth);
      changed = true;
    }
    if (transparentDepth && values.tTransparentDepth.ref.value !== transparentDepth) {
      ValueCell.update(values.tTransparentDepth, transparentDepth);
      changed = true;
    }
    if (changed) this.renderable.update();

    if (this.colorTexture !== target.texture) {
      this.compositeTarget.color = [target.texture];
      this.colorTexture = target.texture;
    }
    b.begin(this.compositeTarget, { label: 'clip ghost composite' });
    if (b.drawing) {
      const { x, y, width, height } = camera.viewport;
      this.graphics.setViewport(x, y, width, height);
      this.graphics.setScissor(x, y, width, height);
      ValueCell.update(
        values.uTexSizeInv,
        Vec2.set(values.uTexSizeInv.ref.value, 1 / target.getWidth(), 1 / target.getHeight()),
      );
      ValueCell.update(
        values.uGhostTexSizeInv,
        Vec2.set(values.uGhostTexSizeInv.ref.value, 1 / this.target.getWidth(), 1 / this.target.getHeight()),
      );
      ValueCell.updateIfChanged(values.uGhostScale, this.scale);
      ValueCell.updateIfChanged(values.uHasTransparentDepth, !!transparentDepth);
      ValueCell.updateIfChanged(values.uTransparentThreshold, transparentThreshold);
      ValueCell.updateIfChanged(values.uIsOrtho, camera.state.mode === 'orthographic' ? 1 : 0);
      ValueCell.updateIfChanged(values.uNear, camera.near);
      ValueCell.updateIfChanged(values.uFar, camera.far);
      ValueCell.update(values.uColor, colorToVec3(values.uColor.ref.value, props.color, colorSpace));
      ValueCell.updateIfChanged(values.uAlpha, props.alpha);
      ValueCell.updateIfChanged(values.uEdgeAlpha, props.edgeAlpha);
    }
    b.quad(this.renderable, RenderState.Premultiplied);
  }

  dispose() {
    this.renderable.dispose();
    this.compositeTarget.destroy();
  }
}

//

export const ClipGhostSchema = {
  ...QuadSchema,
  tGhostDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  dPackedDepth: DefineSpec('boolean'),
  tTransparentDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  uHasTransparentDepth: UniformSpec('b'),
  uTransparentThreshold: UniformSpec('f'),
  uTexSizeInv: UniformSpec('v2'),
  uGhostTexSizeInv: UniformSpec('v2'),
  /** texels a pixel of the ghost's target: the frame's grid, a texel exactly `1 / scale` pixels (`reducedSize`) */
  uGhostScale: UniformSpec('f'),
  uIsOrtho: UniformSpec('f'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uColor: UniformSpec('v3'),
  uAlpha: UniformSpec('f'),
  uEdgeAlpha: UniformSpec('f'),
  uEdgeDistance: UniformSpec('f'),
};
export const ClipGhostShaderCode = ShaderCode('clip-ghost');
type ClipGhostRenderable = ComputeRenderable<Values<typeof ClipGhostSchema>>;

function getClipGhostRenderable(ctx: GraphicsContext, ghostDepth: Texture, depth: Texture): ClipGhostRenderable {
  const values: Values<typeof ClipGhostSchema> = {
    ...QuadValues,
    tGhostDepth: ValueCell.create(ghostDepth),
    tDepth: ValueCell.create(depth),
    dPackedDepth: ValueCell.create(false),
    // placeholder until a transparent layer is read
    tTransparentDepth: ValueCell.create(ghostDepth),
    uHasTransparentDepth: ValueCell.create(false),
    uTransparentThreshold: ValueCell.create(0.4),
    uTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uGhostTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uGhostScale: ValueCell.create(1),
    uIsOrtho: ValueCell.create(0),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uColor: ValueCell.create(Vec3()),
    uAlpha: ValueCell.create(0.15),
    uEdgeAlpha: ValueCell.create(0.5),
    uEdgeDistance: ValueCell.create(EdgeDistance),
  };

  const schema = { ...ClipGhostSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', ClipGhostShaderCode, schema, values);
  return createComputeRenderable(renderItem, values);
}
