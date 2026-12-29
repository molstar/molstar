/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import { isTimingMode } from '@molstar/core/util/debug';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import type { GraphicsContext, RenderTargetType } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { type ComputeRenderable, createComputeRenderable } from '@molstar/graphics/gl/renderable';
import { DefineSpec, TextureSpec, UniformSpec, type Values } from '@molstar/graphics/gl/renderable/schema';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { createNullTexture, type Texture } from '@molstar/graphics/gl/texture';
import type { Viewport } from '../camera/util.js';
import type { ICamera } from '../camera.js';
import { updateBounds } from '../effects/effect.js';
import type { PassBuilder } from './pass-builder.js';
import type { PassTargets } from './pass-targets.js';
import { GlowLightParams, type GlowLightProps } from './params.js';
// its programs, per backend (`programs/*.glsl-programs.ts`, `*.wgsl-programs.ts`)
import './programs/glow-light.glsl-programs.js';
import './programs/glow-light.wgsl-programs.js';

export { GlowLightParams, type GlowLightProps };

/** The smallest cell's side in pixels */
const MinCellSize = 8;
/** The largest cell's side: `MinCellSize * 2^MaxCellLevel` pixels (2048) */
const MaxCellLevel = 8;

/**
 * The cell level for a radius covering `radiusPixels` on screen: the cells at least as large (three cells reach the
 * three radii the light ends at), at least 8 pixels
 */
export function getGlowLightCellLevel(radiusPixels: number) {
  if (!(radiusPixels > MinCellSize)) return 0;
  return Math.min(MaxCellLevel, Math.ceil(Math.log2(radiusPixels / MinCellSize)));
}

/**
 * How far the light reaches past a pixel for a radius covering `radiusPixels` on screen, in pixels: the gather's 7x7
 * cells about the pixel's own, four cells a side at the level the radius takes, and the half resolution's upsampling
 */
export function getGlowLightPixelReach(radiusPixels: number) {
  return 4 * MinCellSize * 2 ** getGlowLightCellLevel(radiusPixels) + 2;
}

/**
 * The glow light: the light emissive objects cast on the geometry near them, in screen space from the emissive render.
 * The render reduced to cells (the emitted light, its emission-weighted distance and, with half-float cells, position,
 * premultiplied: a point light per cell), their size per frame by the radius on screen two radii in front of the
 * camera's target (`getGlowLightCellLevel`): every pixel into cells of 8 pixels (the smallest level) or 16 (2x2
 * filtered reads), then halved level by level (each cell the average of 2x2 below), so every emitting pixel counts at
 * any size. Then gathered per pixel of the opaque scene (at half the resolution by default, the view distance in
 * alpha: the compose program upsamples by it) from the 7x7 cells about its own, each read once at its centre and a
 * point light where its emitters are (the cell's centre with 8-bit cells), of its emitting area by an atom's disk,
 * falling off with the 3D distance (`radius`, in scene units: the reach, not the brightness) and faded by its
 * distance to the pixel in cells: no cell enters or leaves at once, the light the same at any cell size, so neither
 * edges nor steps with zoom; added in the compose program. Not shadowed: a bounded tint, not lighting. The cells are
 * the frame's: a tile of an image (`Camera.Crop`) has them where the whole frame has them, a view of part of the target
 * from its own first pixel (`frameOffset`), its first ones in part
 */
export class GlowLightPass {
  private readonly graphics: GraphicsContext;
  /**
   * the light per pixel of the opaque scene, added by the compose program; a view of part of the canvas from the
   * target's first pixel, two of the view's own pixels to one of the light's (`render`)
   */
  readonly target: RenderTarget;
  /** the light per pixel of the transparent front surface (`GlowLightProps.transparency`), added before its blend */
  readonly transparentTarget: RenderTarget;
  /** the cells per level, `MinCellSize * 2^level` pixels each: the reduction's (0 or 1) and the halved ones above */
  private readonly levelTargets: RenderTarget[] = [];
  /** level `k` halved into level `k + 1` (from 1) */
  private readonly downRenderables: DownRenderable[] = [];
  /** the cells' emission-weighted position per level (half-float cells only), and its halving */
  private readonly positionTargets: RenderTarget[] = [];
  private readonly downPositionRenderables: DownRenderable[] = [];
  private readonly reduceRenderable: ReduceRenderable;
  /** the reduction's positions (`dPosition`), its values but the define shared with `reduceRenderable` */
  private readonly reducePositionRenderable: ReduceRenderable | undefined;
  private readonly gatherRenderable: GatherRenderable;
  private readonly gatherTransparentRenderable: GatherRenderable;
  /** both gathers: their uniforms the same */
  private readonly gathers: readonly GatherRenderable[];
  /** the canvas's size (the target's at full resolution) */
  private width: number;
  private height: number;
  /** whether the light is gathered at half the resolution (`GlowLightProps.halfResolution`) */
  private halfResolution = true;
  /** whether the last `update` had transparent emitters and receivers: the second gather drawn */
  private transparent = false;
  /**
   * the frame's pixel the target's first is, from its first row (its top on WebGPU, its bottom on WebGL: the cells'
   * index the backend's): a tile of an image's offset in it, less a view's in the target (negative there)
   */
  private readonly frameOffset: [x: number, y: number] = [0, 0];

  constructor(targets: PassTargets, width: number, height: number) {
    const graphics = (this.graphics = targets.graphics);
    this.width = width;
    this.height = height;
    // half-float where rendered into (and filtered, the cells): the light above 1 near a strong emitter, the cells'
    // distance precise
    const { halfFloatRenderTarget, halfFloatTextureLinear } = graphics.capabilities;
    const type: RenderTargetType = halfFloatRenderTarget ? 'fp16' : 'uint8';
    const cellType: RenderTargetType = halfFloatRenderTarget && halfFloatTextureLinear ? 'fp16' : 'uint8';
    // halved level by level in half-float only: 8 bits rounded per level lose the faint light (a channel's average
    // below half a step); 8-bit cells reduced at their level directly (strided reads)
    this.halving = cellType === 'fp16';
    const [tw, th] = this.targetSize();
    this.target = targets.createRenderTarget(tw, th, 'none', type, 'nearest');
    this.transparentTarget = targets.createRenderTarget(tw, th, 'none', type, 'nearest');
    // the cells of the whole target, sized per frame (`updateCells`): a corner of a larger one would be at the top on
    // WebGL and the bottom on WebGPU (the viewport's origin top-left, the shaders' cell index the backend's)
    for (let level = 0; level <= MaxCellLevel; ++level) {
      const [cw, ch] = cellCount(width, height, MinCellSize * 2 ** level);
      this.levelTargets[level] = targets.createRenderTarget(cw, ch, 'none', cellType, 'linear');
      if (this.halving) this.positionTargets[level] = targets.createRenderTarget(cw, ch, 'none', 'fp16', 'linear');
    }

    const nullTexture = createNullTexture();
    for (let level = 1; level < MaxCellLevel; ++level) {
      this.downRenderables[level] = getDownRenderable(graphics, this.levelTargets[level].texture);
      if (this.halving) {
        this.downPositionRenderables[level] = getDownRenderable(graphics, this.positionTargets[level].texture);
      }
    }
    this.reduceRenderable = getReduceRenderable(graphics, nullTexture);
    if (this.halving) {
      const values = { ...this.reduceRenderable.values, dPosition: ValueCell.create(true) };
      const renderItem = graphics.createComputeRenderItem('triangles', ReduceShaderCode, { ...ReduceSchema }, values);
      this.reducePositionRenderable = createComputeRenderable(renderItem, values);
    }
    this.gatherRenderable = getGatherRenderable(graphics, nullTexture, false, this.halving);
    this.gatherTransparentRenderable = getGatherRenderable(graphics, nullTexture, true, this.halving);
    this.gathers = [this.gatherRenderable, this.gatherTransparentRenderable];
    this.setTexSizes(width, height);
  }

  /** whether a target's first row is its top (WebGPU), not its bottom */
  private get isTopDown() {
    return this.graphics.capabilities.backend === 'webgpu';
  }

  /** the light's target size: half the canvas's (rounded up) or the full */
  private targetSize(): [number, number] {
    if (!this.halfResolution) return [this.width, this.height];
    return [Math.ceil(this.width / 2), Math.ceil(this.height / 2)];
  }

  /**
   * The canvas's size in the light's pixels: half of it (the last pixel in part, its target's rounded up) or the full;
   * its pixels two of the canvas's exactly, so that a tile's are the whole frame's
   */
  get gridSize(): [number, number] {
    return this.halfResolution ? [this.width / 2, this.height / 2] : [this.width, this.height];
  }

  private setTexSizes(width: number, height: number) {
    const reduce = this.reduceRenderable.values;
    ValueCell.update(reduce.uTexSizeInv, Vec2.set(reduce.uTexSizeInv.ref.value, 1 / width, 1 / height));
    for (const { values } of this.gathers) {
      ValueCell.update(values.uTexSizeInv, Vec2.set(values.uTexSizeInv.ref.value, 1 / width, 1 / height));
    }
    for (let level = 0; level <= MaxCellLevel; ++level) {
      const [cw, ch] = cellCount(width, height, MinCellSize * 2 ** level);
      this.levelTargets[level].setSize(cw, ch);
      this.positionTargets[level]?.setSize(cw, ch);
      for (const down of [this.downRenderables[level], this.downPositionRenderables[level]]) {
        if (down) ValueCell.update(down.values.uInSize, Vec2.set(down.values.uInSize.ref.value, cw, ch));
      }
    }
    this.updateTarget();
    this.updateCells(this.level, true);
  }

  /** the targets at their size (`targetSize`), the gathers' uv by the canvas's size in their pixels (`gridSize`) */
  private updateTarget() {
    const [tw, th] = this.targetSize();
    this.target.setSize(tw, th);
    this.transparentTarget.setSize(tw, th);
    const [gw, gh] = this.gridSize;
    for (const { values } of this.gathers) {
      ValueCell.update(values.uOutSizeInv, Vec2.set(values.uOutSizeInv.ref.value, 1 / gw, 1 / gh));
      ValueCell.updateIfChanged(values.uSampleShift, this.halfResolution ? -0.25 : 0);
    }
  }

  /** the cells' level this frame: `MinCellSize * 2^level` pixels each */
  private level = 0;

  /** the level the reduction draws: the cells of 8 pixels at level 0, else of 16 (2x2 filtered reads), halved after */
  private get baseLevel() {
    if (!this.halving) return this.level;
    return this.level === 0 ? 0 : 1;
  }

  /** whether the cells are halved level by level (half-float cells), else reduced at their level */
  private readonly halving: boolean;

  /** the cells this frame: at `level`, the gathers' reads of them */
  private get cellTarget() {
    return this.levelTargets[this.level];
  }

  /** the gather's positions this frame (none with 8-bit cells: the light at the reads) */
  private positionTexture(gather: GatherRenderable): [ValueCell<Texture>, Texture][] {
    const target = this.positionTargets[this.level];
    return target ? [[gather.values.tCellPositions, target.texture]] : [];
  }

  /** the cells at `level`, the reads of them */
  private updateCells(level: number, force = false) {
    if (level === this.level && !force) return;
    this.level = level;
    const size = MinCellSize * 2 ** level;
    const { width, height } = this;
    const cw = this.cellTarget.getWidth();
    const ch = this.cellTarget.getHeight();
    const reduce = this.reduceRenderable.values;
    const base = this.baseLevel;
    ValueCell.updateIfChanged(reduce.uCellSize, MinCellSize * 2 ** base);
    ValueCell.updateIfChanged(reduce.uStride, 2 ** base);
    for (const { values } of this.gathers) {
      ValueCell.updateIfChanged(values.uCellSize, size);
      ValueCell.update(values.uCellTexSizeInv, Vec2.set(values.uCellTexSizeInv.ref.value, 1 / cw, 1 / ch));
      // a full-size uv to the cells' (the last cells partly outside the image)
      ValueCell.update(values.uCellScale, Vec2.set(values.uCellScale.ref.value, width / size / cw, height / size / ch));
    }
    this.updateOffsets();
  }

  /**
   * The cells keyed to the frame (`frameOffset`): at each level the target's first pixel this far into its first cell,
   * and a halving's first cell the second of its pair where the level below's grid starts at an odd cell
   */
  private updateOffsets() {
    const [fx, fy] = this.frameOffset;
    const base = MinCellSize * 2 ** this.baseLevel;
    const r = this.reduceRenderable.values.uCellOffset;
    if (r.ref.value[0] !== mod(fx, base) || r.ref.value[1] !== mod(fy, base)) {
      ValueCell.update(r, Vec2.set(r.ref.value, mod(fx, base), mod(fy, base)));
    }
    for (let level = this.baseLevel; level < this.level; ++level) {
      const s = MinCellSize * 2 ** level;
      const sx = mod(Math.floor(fx / s), 2);
      const sy = mod(Math.floor(fy / s), 2);
      for (const down of [this.downRenderables[level], this.downPositionRenderables[level]]) {
        const v = down?.values.uInShift;
        if (v && (v.ref.value[0] !== sx || v.ref.value[1] !== sy)) ValueCell.update(v, Vec2.set(v.ref.value, sx, sy));
      }
    }
    const size = MinCellSize * 2 ** this.level;
    for (const { values } of this.gathers) {
      const g = values.uCellOffset;
      if (g.ref.value[0] !== mod(fx, size) || g.ref.value[1] !== mod(fy, size)) {
        ValueCell.update(g, Vec2.set(g.ref.value, mod(fx, size), mod(fy, size)));
      }
    }
  }

  setSize(width: number, height: number) {
    if (width === this.width && height === this.height) return;
    this.width = width;
    this.height = height;
    this.setTexSizes(width, height);
  }

  getByteCount() {
    let count = this.target.getByteCount() + this.transparentTarget.getByteCount();
    for (const target of [...this.levelTargets, ...this.positionTargets]) count += target.getByteCount();
    return count;
  }

  dispose() {
    this.reduceRenderable.dispose();
    this.reducePositionRenderable?.dispose();
    for (const down of [...this.downRenderables, ...this.downPositionRenderables]) down?.dispose();
    for (const gather of this.gathers) gather.dispose();
    this.target.destroy();
    this.transparentTarget.destroy();
    for (const target of [...this.levelTargets, ...this.positionTargets]) target?.destroy();
  }

  /**
   * `emissive` the emissive render of the opaque emitters (the compose's, `EmissiveRenders`); `transparent` the
   * transparent layer where it casts and receives the light (`GlowLightProps.transparency`, the transparency blended):
   * its emitters alone, its front depth and its colour
   */
  update(
    color: Texture,
    emissive: Texture,
    depthOpaque: Texture,
    props: GlowLightProps,
    camera: ICamera,
    transparent?: { readonly emissive: Texture; readonly depth: Texture; readonly color: Texture },
  ) {
    const reduce = this.reduceRenderable;
    if (props.halfResolution !== this.halfResolution) {
      this.halfResolution = props.halfResolution;
      this.updateTarget();
    }
    // the cells by the radius on screen at the camera's target (before the textures: the gathers read their level's)
    const isOrthoCamera = camera.state.mode === 'orthographic';
    const projectionScale = (camera.projection[5] * camera.viewport.height) / 2;
    // at two radii in front of the camera's target: the light of nearer geometry within the window too
    const distance = isOrthoCamera
      ? 1
      : Math.max(camera.near, Vec3.distance(camera.state.position, camera.state.target) - 2 * props.radius);
    // the view's offset in its frame (a tile's: the crop's from its top-left), less its own in the target, from their
    // first rows
    const { crop, viewport } = camera;
    const tile = crop?.enabled ? crop : undefined;
    const fx = (tile ? tile.offsetX : 0) - viewport.x;
    const fy = this.isTopDown
      ? (tile ? tile.offsetY : 0) - viewport.y
      : (tile ? tile.fullHeight - tile.offsetY - viewport.height : 0) - (this.height - viewport.y - viewport.height);
    const offsetChanged = this.frameOffset[0] !== fx || this.frameOffset[1] !== fy;
    this.frameOffset[0] = fx;
    this.frameOffset[1] = fy;
    this.updateCells(getGlowLightCellLevel((props.radius * projectionScale) / Math.max(distance, 1e-3)));
    if (offsetChanged) this.updateOffsets();

    this.transparent = !!transparent;
    let reduceNeedsUpdate = setTextures([
      [reduce.values.tEmissive, emissive],
      [reduce.values.tDepth, depthOpaque],
    ]);
    if (reduce.values.dTransparency.ref.value !== this.transparent) {
      ValueCell.update(reduce.values.dTransparency, this.transparent);
      reduceNeedsUpdate = true;
    }
    if (transparent) {
      const changed = setTextures([
        [reduce.values.tEmissiveTransparent, transparent.emissive],
        [reduce.values.tDepthTransparent, transparent.depth],
      ]);
      reduceNeedsUpdate = changed || reduceNeedsUpdate;
      const t = this.gatherTransparentRenderable;
      const gatherNeedsUpdate = setTextures([
        [t.values.tColor, transparent.color],
        [t.values.tEmissive, transparent.emissive],
        [t.values.tDepth, transparent.depth],
        [t.values.tCells, this.cellTarget.texture],
        ...this.positionTexture(t),
      ]);
      if (gatherNeedsUpdate) t.update();
    }
    if (reduceNeedsUpdate) {
      reduce.update();
      this.reducePositionRenderable?.update();
    }

    const gather = this.gatherRenderable;
    const texturesChanged = setTextures([
      [gather.values.tColor, color],
      [gather.values.tEmissive, emissive],
      [gather.values.tDepth, depthOpaque],
      [gather.values.tCells, this.cellTarget.texture],
      ...this.positionTexture(gather),
    ]);
    if (texturesChanged) gather.update();

    const isOrtho = camera.state.mode === 'orthographic' ? 1 : 0;
    for (const values of [reduce.values, ...this.gathers.map((g) => g.values)]) {
      ValueCell.updateIfChanged(values.uNear, camera.near);
      ValueCell.updateIfChanged(values.uFar, camera.far);
      ValueCell.updateIfChanged(values.uIsOrtho, isOrtho);
    }
    // the projection's x and y scale and offset (perspective: by the view distance; orthographic: the translation)
    const p = camera.projection;
    const ox = isOrtho ? p[12] : p[8];
    const oy = isOrtho ? p[13] : p[9];
    // pixels a scene unit covers at a view distance of 1 (orthographic: at any)
    const pixelScale = (p[5] * camera.viewport.height) / 2;
    for (const { values } of this.gathers) {
      ValueCell.update(values.uProjection, Vec4.set(values.uProjection.ref.value, p[0], p[5], ox, oy));
      ValueCell.updateIfChanged(values.uPixelScale, pixelScale);
      ValueCell.updateIfChanged(values.uFogNear, camera.fogNear);
      ValueCell.updateIfChanged(values.uFogFar, camera.fogFar);
      ValueCell.updateIfChanged(values.uRadius, props.radius);
      ValueCell.updateIfChanged(values.uIntensity, props.intensity);
    }
  }

  /**
   * Writes the light to `target` (and `transparentTarget` with a transparent layer) from the emissive renders given to
   * `update`; the compose program adds it
   */
  render(b: PassBuilder, viewport: Viewport) {
    const { graphics } = this;
    const timing = isTimingMode && b.drawing;
    if (timing) graphics.timer.group('GlowLightPass.render');
    const state = RenderState.Default;

    // the cells of the whole target (a view's, side by side, among them: the gather reads within its own) of this
    // view's emitters alone (a cell at the seam none of the other view's), at the reduction's level, then halved up to
    // this frame's
    if (b.drawing) updateBounds(this.reduceRenderable.values.uBounds, viewport, this.width, this.height);
    const cells = (target: RenderTarget, label: string, renderable: ComputeRenderable<any>) => {
      if (b.drawing) {
        graphics.setViewport(0, 0, target.getWidth(), target.getHeight());
        graphics.setScissor(0, 0, target.getWidth(), target.getHeight());
      }
      b.begin(target, { label });
      b.quad(renderable, state);
    };
    cells(this.levelTargets[this.baseLevel], 'glow light cells', this.reduceRenderable);
    for (let level = this.baseLevel; level < this.level; ++level) {
      cells(this.levelTargets[level + 1], 'glow light cells down', this.downRenderables[level]);
    }
    if (this.reducePositionRenderable) {
      cells(this.positionTargets[this.baseLevel], 'glow light positions', this.reducePositionRenderable);
      for (let level = this.baseLevel; level < this.level; ++level) {
        cells(this.positionTargets[level + 1], 'glow light positions down', this.downPositionRenderables[level]);
      }
    }

    // the view from the target's first pixel, wherever it is in the canvas: half the resolution's pairs of pixels are
    // the view's own, at an odd offset too
    const scale = this.halfResolution ? 0.5 : 1;
    const vw = Math.ceil(viewport.width * scale);
    const vh = Math.ceil(viewport.height * scale);
    const vy = this.isTopDown ? 0 : this.target.getHeight() - vh;
    const gathers: [RenderTarget, GatherRenderable, string][] = [[this.target, this.gatherRenderable, 'glow light']];
    if (this.transparent) {
      gathers.push([this.transparentTarget, this.gatherTransparentRenderable, 'glow light transparent']);
    }
    for (const [target, gather, label] of gathers) {
      if (b.drawing) {
        graphics.setViewport(0, vy, vw, vh);
        graphics.setScissor(0, vy, vw, vh);
        updateBounds(gather.values.uBounds, viewport, this.width, this.height);
      }
      b.begin(target, { label });
      b.quad(gather, state);
    }

    if (timing) graphics.timer.groupEnd('GlowLightPass.render');
  }
}

/** Sets each cell to its texture; returns whether any changed (the renderable then updated) */
function setTextures(textures: readonly [ValueCell<Texture>, Texture][]) {
  let changed = false;
  for (const [cell, texture] of textures) {
    if (cell.ref.value !== texture) {
      ValueCell.update(cell, texture);
      changed = true;
    }
  }
  return changed;
}

/** the cells of `size` covering `width` × `height` pixels from any offset in the frame's cells (`frameOffset`) */
function cellCount(width: number, height: number, size: number): [number, number] {
  return [Math.ceil((width + size - 1) / size), Math.ceil((height + size - 1) / size)];
}

/** `v` modulo `m`, positive */
const mod = (v: number, m: number) => v - Math.floor(v / m) * m;

//

export const ReduceSchema = {
  ...QuadSchema,
  // linear: the reduction's reads at the larger cells between pixels (2x2 averaged)
  tEmissive: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** the transparent emitters alone (`EmissiveRenders.transparentTexture`), at the transparent front depth */
  tEmissiveTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDepthTransparent: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  dTransparency: DefineSpec('boolean'),
  /** the emission-weighted position (rg) instead of the light */
  dPosition: DefineSpec('boolean'),
  uTexSizeInv: UniformSpec('v2'),
  /** the view's rectangle: its pixels alone reduced (no other view's emitters in a cell at a stereo seam) */
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  /** a cell's side in pixels */
  uCellSize: UniformSpec('f'),
  /** the pixels between a cell's 8x8 reads */
  uStride: UniformSpec('f'),
  /** how far the target's first pixel is into its first cell (the frame's cells: `GlowLightPass.frameOffset`) */
  uCellOffset: UniformSpec('v2'),
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uIsOrtho: UniformSpec('f'),
};
export const ReduceShaderCode = ShaderCode('Glow Light Reduce');
type ReduceRenderable = ComputeRenderable<Values<typeof ReduceSchema>>;

function getReduceRenderable(ctx: GraphicsContext, texture: Texture): ReduceRenderable {
  const values: Values<typeof ReduceSchema> = {
    ...QuadValues,
    tEmissive: ValueCell.create(texture),
    tDepth: ValueCell.create(texture),
    tEmissiveTransparent: ValueCell.create(texture),
    tDepthTransparent: ValueCell.create(texture),
    dTransparency: ValueCell.create(false),
    dPosition: ValueCell.create(false),
    uTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uCellSize: ValueCell.create(MinCellSize),
    uStride: ValueCell.create(1),
    uCellOffset: ValueCell.create(Vec2()),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uIsOrtho: ValueCell.create(0),
  };
  const renderItem = ctx.createComputeRenderItem('triangles', ReduceShaderCode, { ...ReduceSchema }, values);
  return createComputeRenderable(renderItem, values);
}

export const DownSchema = {
  ...QuadSchema,
  tIn: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  /** the level below's cell count */
  uInSize: UniformSpec('v2'),
  /** 1 where a cell's pair below starts a cell before the first (the frame's grid: `GlowLightPass.frameOffset`) */
  uInShift: UniformSpec('v2'),
};
export const DownShaderCode = ShaderCode('Glow Light Down');
type DownRenderable = ComputeRenderable<Values<typeof DownSchema>>;

function getDownRenderable(ctx: GraphicsContext, input: Texture): DownRenderable {
  const values: Values<typeof DownSchema> = {
    ...QuadValues,
    tIn: ValueCell.create(input),
    uInSize: ValueCell.create(Vec2.create(1, 1)),
    uInShift: ValueCell.create(Vec2()),
  };
  const renderItem = ctx.createComputeRenderItem('triangles', DownShaderCode, { ...DownSchema }, values);
  return createComputeRenderable(renderItem, values);
}

export const GatherSchema = {
  ...QuadSchema,
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tEmissive: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  tDepth: TextureSpec('texture', 'rgba', 'ubyte', 'nearest'),
  tCells: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  /** on the transparent front surface: `tDepth` the transparent depth, `tColor` its colour, `tEmissive` its emitters' */
  dTransparentReceiver: DefineSpec('boolean'),
  /** the cells' emission-weighted position (`tCellPositions`, half-float cells): the light where its emitters are */
  tCellPositions: TextureSpec('texture', 'rgba', 'ubyte', 'linear'),
  dCellPositions: DefineSpec('boolean'),
  uTexSizeInv: UniformSpec('v2'),
  uCellTexSizeInv: UniformSpec('v2'),
  /** the inverse of the canvas's size in the target's pixels (`GlowLightPass.gridSize`): the uv its pixels take */
  uOutSizeInv: UniformSpec('v2'),
  /**
   * what a target pixel's centre adds to be at the centre of the first full-size pixel it covers, in its pixels
   * (`(scale - 1) / 2`: -0.25 at half the size), where the compose program places it (`getGlowLight`)
   */
  uSampleShift: UniformSpec('f'),
  /** a cell's side in pixels this frame */
  uCellSize: UniformSpec('f'),
  /** a full-size uv to the cells' (the cells of this frame in a corner of their target) */
  uCellScale: UniformSpec('v2'),
  /** how far the target's first pixel is into its first cell, in pixels (`GlowLightPass.frameOffset`) */
  uCellOffset: UniformSpec('v2'),
  uBounds: { ...UniformSpec('v4'), windowRect: 'bounds' as const },
  uNear: UniformSpec('f'),
  uFar: UniformSpec('f'),
  uIsOrtho: UniformSpec('f'),
  /** the projection's x and y scale and offset */
  uProjection: UniformSpec('v4'),
  /** pixels a scene unit covers at a view distance of 1 (orthographic: at any) */
  uPixelScale: UniformSpec('f'),
  uFogNear: UniformSpec('f'),
  uFogFar: UniformSpec('f'),
  uRadius: UniformSpec('f'),
  uIntensity: UniformSpec('f'),
};
export const GatherShaderCode = ShaderCode('Glow Light Gather');
type GatherRenderable = ComputeRenderable<Values<typeof GatherSchema>>;

function getGatherRenderable(
  ctx: GraphicsContext,
  texture: Texture,
  transparentReceiver: boolean,
  cellPositions: boolean,
): GatherRenderable {
  const values: Values<typeof GatherSchema> = {
    ...QuadValues,
    tColor: ValueCell.create(texture),
    tEmissive: ValueCell.create(texture),
    tDepth: ValueCell.create(texture),
    tCells: ValueCell.create(texture),
    dTransparentReceiver: ValueCell.create(transparentReceiver),
    tCellPositions: ValueCell.create(texture),
    dCellPositions: ValueCell.create(cellPositions),
    uTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uCellTexSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uOutSizeInv: ValueCell.create(Vec2.create(1, 1)),
    uSampleShift: ValueCell.create(-0.25),
    uCellSize: ValueCell.create(MinCellSize),
    uCellScale: ValueCell.create(Vec2.create(1, 1)),
    uCellOffset: ValueCell.create(Vec2()),
    uBounds: ValueCell.create(Vec4.create(0, 0, 1, 1)),
    uNear: ValueCell.create(1),
    uFar: ValueCell.create(10000),
    uIsOrtho: ValueCell.create(0),
    uProjection: ValueCell.create(Vec4.create(1, 1, 0, 0)),
    uPixelScale: ValueCell.create(1),
    uFogNear: ValueCell.create(10000),
    uFogFar: ValueCell.create(10000),
    uRadius: ValueCell.create(6),
    uIntensity: ValueCell.create(1),
  };
  const renderItem = ctx.createComputeRenderItem('triangles', GatherShaderCode, { ...GatherSchema }, values);
  return createComputeRenderable(renderItem, values);
}
