/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec2, Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import type { RenderCamera } from '../camera.js';
import { QuadSchema, QuadValues } from '../compute/util.js';
import type { GraphicsContext, PipelineRequest } from '../context.js';
import type { RenderPassAttachments } from '../render-pass-attachments.js';
import { RenderState } from '../render-state.js';
import { type ComputeRenderable, createComputeRenderable } from '../renderable.js';
import { ShaderCode } from '../shader-code.js';
import { createNullTexture, type Texture } from '../texture.js';
import type { DirectVolumeValues } from './direct-volume.js';
import { DefineSpec, TextureSpec, UniformSpec, type Values } from './schema.js';
import '../extend/volume-levels.glsl-programs.js';
import '../extend/volume-levels.wgsl-programs.js';

// The levels of detail of a direct volume: the mip levels of its opacity (the transfer function's, averaged), its mean
// value and what lights it, and of its colors where it is colored by value, made on the GPU, which the ray marcher
// samples where a pixel covers several cells (`levels-of-detail.md`). Made where a view wants them, again for another
// transfer function, palette or grid.

/** the cells across of the coarsest level at least: of fewer a volume is a blur */
const MinLevelCells = 16;

/** The levels coarser than the grid of `dim` cells, 0: none */
export function getDirectVolumeLevelCount(dim: Vec3) {
  return Math.max(0, Math.floor(Math.log2(Math.max(dim[0], dim[1], dim[2]) / MinLevelCells)));
}

/**
 * The size of the first level of a grid of `dim` cells with `count` levels: a texel for up to two cells an axis, as many
 * as halve evenly down to the last level, or to one. Each level is then the mean of two by two by two texels of the one
 * before: halved from an odd size one would skip a slice
 */
export function getDirectVolumeLevelDim(dim: Vec3, count: number): Vec3 {
  const last = 2 ** count;
  return Vec3.create(
    ...(dim.map((n) => {
      return n > last ? Math.ceil(n / last) * (last / 2) : 2 ** Math.max(0, Math.ceil(Math.log2(n)) - 1);
    }) as [number, number, number]),
  );
}

export const VolumeLevelsSchema = {
  ...QuadSchema,
  /** the slice of the first level drawn, in its texels */
  uSlice: UniformSpec('f'),
  /** the first level's size (`getDirectVolumeLevelDim`) */
  uLevelDim: UniformSpec('v3'),
  uGridTexDim: UniformSpec('v3'),
  tGridTex: TextureSpec('texture', 'r', 'fp16', 'linear', undefined, { dimension: '3d' }),
  tTransferTex: TextureSpec('image-uint8', 'r', 'ubyte', 'linear'),
  /** whether the colors are made too, by value (`tLevelColorsTex`), a second target */
  dUsePalette: DefineSpec('boolean'),
  uPaletteDomain: UniformSpec('v2'),
  tPalette: TextureSpec('image-uint8', 'rgba', 'ubyte', 'nearest', undefined, { usedIf: ['dUsePalette'] }),
  /** whether they are averaged in linear light: as the samples are blended */
  dLinearColor: DefineSpec('boolean'),
};
type VolumeLevelsValues = Values<typeof VolumeLevelsSchema>;
export const VolumeLevelsShaderCode = ShaderCode('volume-levels', { drawBuffers: 'required' });

/** The values of a direct volume's levels, its renderable's (`DirectVolumeRenderableSchema`) */
export const DirectVolumeLevelsSchema = {
  /** whether drawn by the levels: the program of its own that does, selected by the view (`ViewLevels`) */
  dLevels: DefineSpec('boolean'),
  /**
   * the levels from the first coarser one on, means of what they cover: the opacity per cell, the value, the opacity of
   * what is lit, the slope of the values
   */
  tLevelsTex: TextureSpec('texture', 'rgba', 'fp16', 'linear', undefined, {
    dimension: '3d',
    usedIf: ['dLevels'],
  }),
  /** of the same levels, where colored by value: the colors times the opacity per cell, averaged */
  tLevelColorsTex: TextureSpec('texture', 'rgba', 'fp16', 'linear', undefined, {
    dimension: '3d',
    usedIf: ['dLevels&dUsePalette'],
  }),
  /** the levels coarser than the grid */
  uLevelCount: UniformSpec('f'),
  /** the pixels a cell of a level may cover (`lodTolerance`) a cell's largest size, 0: no levels */
  uLevelScale: UniformSpec('f'),
};
export type DirectVolumeLevelsValues = Values<typeof DirectVolumeLevelsSchema>;

/**
 * The cells a pixel covers from which on the grid blends into its first level, all of it at two (`cellsPerPixel` of the
 * shader). Not from one: both are read where they blend, which takes longer than the grid alone, and up to here the
 * grid's picture is as good
 */
const BlendFrom = 1.5;

/** The size of a pixel of `camera`'s view at `depth` before it */
function getPixelSize(camera: RenderCamera, depth: number) {
  const size = 2 / (camera.projection[5] * Math.max(1, camera.viewport.height));
  return camera.state.mode === 'orthographic' ? size : size * depth;
}

const tmpCenter = Vec3();
/** The depth of the farthest point of `values`' instances in `camera`'s view, `groupView` the scene's transform */
function getFarDepth(values: DirectVolumeValues, camera: RenderCamera, groupView: Mat4) {
  const sphere = values.boundingSphere.ref.value;
  // moved as the vertex stage has it
  const objectTransform = values.uObjectTransform.ref.value;
  const [x, y, z] = Vec3.transformMat4(tmpCenter, sphere.center, objectTransform);
  const radius = sphere.radius * Mat4.getMaxScaleOnAxis(objectTransform);
  const g = groupView;
  const s = camera.scale;
  const px = (g[0] * x + g[4] * y + g[8] * z) * s + g[12];
  const py = (g[1] * x + g[5] * y + g[9] * z) * s + g[13];
  const pz = (g[2] * x + g[6] * y + g[10] * z) * s + g[14];
  const v = camera.view;
  return radius * s - (v[2] * px + v[6] * py + v[10] * pz + v[14]);
}

export interface DirectVolumeLevels {
  readonly values: DirectVolumeLevelsValues;
  /** whether the last view prepared wants them, and they are made (drawing) or will be (preparing) */
  readonly isWanted: boolean;
  /**
   * Makes the levels `camera` wants of `values` at `scale` of its resolution, no pass open: once the program that does
   * is compiled, asked for here; that alone where not `isDrawing`. Whether they were made (a pass drawn), and whether
   * the renderable's values changed
   */
  prepare(
    camera: RenderCamera,
    groupView: Mat4,
    scale: number,
    isDrawing: boolean,
  ): { readonly isMade: boolean; readonly isChanged: boolean };
  /** the bytes of the levels held */
  getByteCount(): number;
  destroy(): void;
}

/** `dLinearColor`: the renderable's (`GlobalDefineValues`) */
export function createDirectVolumeLevels(
  graphics: GraphicsContext,
  of: DirectVolumeValues,
  dLinearColor: ValueCell<boolean>,
): DirectVolumeLevels {
  const { capabilities, resources } = graphics;
  const isSupported = capabilities.texture3d && capabilities.halfFloatRenderTarget;
  const createTexture = () => resources.texture('volume-float16', 'rgba', 'fp16', 'linear');

  // bound whether there are levels or not
  let texture: Texture | undefined;
  let colors: Texture | undefined;
  if (capabilities.texture3d) {
    texture = createTexture();
    texture.define(1, 1, 1);
    colors = createTexture();
    colors.define(1, 1, 1);
  }
  const values: DirectVolumeLevelsValues = {
    dLevels: ValueCell.create(false as boolean),
    tLevelsTex: ValueCell.create(texture ?? createNullTexture()),
    tLevelColorsTex: ValueCell.create(colors ?? createNullTexture()),
    uLevelCount: ValueCell.create(0),
    uLevelScale: ValueCell.create(0),
  };

  let renderable: ComputeRenderable<VolumeLevelsValues> | undefined;
  let target: RenderPassAttachments | undefined;
  // what the levels are of: the grid's texture and the transfer function's opacities, kept (`updateValues` writes
  // them anew with every prop)
  let madeGrid: Texture | undefined;
  const madeTransfer = new Uint8Array(of.tTransferTex.ref.value.array.length);
  // and the palette's cell where they are colored, -1 where not, its domain and the light they are averaged in
  let madePalette = -1;
  let madeLinear = false;
  const madeDomain = Vec2();

  /** whether the colors are the palette's, by the values, which a level has its own of */
  const isColored = () => of.dUsePalette.ref.value && of.dColorType.ref.value === 'direct';

  const isCurrent = () => {
    if (madeGrid !== of.tGridTex.ref.value) return false;
    if (isColored()) {
      if (madePalette !== of.tPalette.ref.version || madeLinear !== dLinearColor.ref.value) return false;
      if (!Vec2.areEqual(madeDomain, of.uPaletteDomain.ref.value)) return false;
    }
    const transfer = of.tTransferTex.ref.value.array;
    for (let i = 0; i < transfer.length; ++i) if (transfer[i] !== madeTransfer[i]) return false;
    return true;
  };

  /** whether they are made: not where their program is being compiled, or only that is asked for (not `isDrawing`) */
  const make = (dim: Vec3, count: number, isDrawing: boolean) => {
    const hasColors = isColored();
    const isLinear = hasColors && dLinearColor.ref.value;
    if (renderable) {
      const { dUsePalette, dLinearColor } = renderable.values;
      if (dUsePalette.ref.value !== hasColors || dLinearColor.ref.value !== isLinear) {
        // another program, the first of another number of targets
        renderable.dispose();
        renderable = undefined;
      }
    }
    if (!renderable) {
      const v: VolumeLevelsValues = {
        ...QuadValues,
        uSlice: ValueCell.create(0),
        uLevelDim: ValueCell.create(Vec3()),
        uGridTexDim: of.uGridTexDim,
        tGridTex: of.tGridTex,
        tTransferTex: of.tTransferTex,
        dUsePalette: ValueCell.create(hasColors),
        uPaletteDomain: of.uPaletteDomain,
        tPalette: of.tPalette,
        dLinearColor: ValueCell.create(isLinear),
      };
      const item = graphics.createComputeRenderItem('triangles', VolumeLevelsShaderCode, { ...VolumeLevelsSchema }, v);
      renderable = createComputeRenderable(item, v);
    }
    const levelDim = getDirectVolumeLevelDim(dim, count);
    const [width, height, depth] = levelDim;
    ValueCell.update(renderable.values.uLevelDim, levelDim);
    texture!.define(width, height, depth);
    if (hasColors) colors!.define(width, height, depth);
    else colors!.define(1, 1, 1);
    const getTargets = (layer: number) => {
      return hasColors
        ? [
            { texture: texture!, layer },
            { texture: colors!, layer },
          ]
        : [{ texture: texture!, layer }];
    };
    target ??= resources.renderPassAttachments([]);
    target.color = getTargets(0);
    const request: PipelineRequest = {
      item: renderable.renderItem,
      variant: 'compute',
      state: RenderState.Default,
      target: graphics.describeTarget(target),
    };
    if (!resources.arePipelinesReady([request])) {
      void resources.preparePipelines([request]);
      return false;
    }
    if (!isDrawing) return false;
    for (let z = 0; z < depth; ++z) {
      target.color = getTargets(z);
      graphics.beginRenderPass(target, { label: 'volume levels' });
      graphics.setRenderState(RenderState.Default);
      graphics.setViewport(0, 0, width, height);
      graphics.setScissor(0, 0, width, height);
      ValueCell.updateIfChanged(renderable.values.uSlice, z);
      renderable.update();
      renderable.render();
    }
    graphics.endRenderPass();
    texture!.mipmap();
    if (hasColors) colors!.mipmap();
    madeGrid = of.tGridTex.ref.value;
    madeTransfer.set(of.tTransferTex.ref.value.array);
    madePalette = hasColors ? of.tPalette.ref.version : -1;
    madeLinear = isLinear;
    Vec2.copy(madeDomain, of.uPaletteDomain.ref.value);
    return true;
  };

  /** the levels of the volume as it is, 0: none */
  const getCount = () => {
    const mode = of.dRenderMode.ref.value;
    return isSupported &&
      of.lodTolerance.ref.value > 0 &&
      of.dGridTexType.ref.value === '3d' &&
      // not of a placeholder, coarse itself
      Vec3.exactEquals(of.uGridTexDim.ref.value, of.uGridDim.ref.value) &&
      !of.dPackedGroup.ref.value &&
      (mode === 'composite' || mode === 'additive')
      ? getDirectVolumeLevelCount(of.uGridTexDim.ref.value)
      : 0;
  };

  let isWanted = false;
  return {
    values,
    get isWanted() {
      return isWanted;
    },
    prepare(camera, groupView, scale, isDrawing) {
      const count = getCount();
      // in the picture's pixels, not those marched
      const levelScale = count > 0 ? (of.lodTolerance.ref.value * scale) / Math.max(...of.uCellDim.ref.value) : 0;
      let isChanged = false;
      if (isDrawing && (values.uLevelCount.ref.value !== count || values.uLevelScale.ref.value !== levelScale)) {
        ValueCell.update(values.uLevelCount, count);
        ValueCell.update(values.uLevelScale, levelScale);
        isChanged = true;
      }
      // where a pixel covers enough cells at the volume's far side
      isWanted =
        count > 0 &&
        (getPixelSize(camera, getFarDepth(of, camera, groupView)) / (scale * camera.scale)) * levelScale > BlendFrom;
      if (!isWanted || isCurrent()) return { isMade: false, isChanged };
      const isMade = make(of.uGridTexDim.ref.value, count, isDrawing);
      if (isMade) {
        ValueCell.update(values.tLevelsTex, texture!);
        ValueCell.update(values.tLevelColorsTex, colors!);
      }
      if (isDrawing) isWanted = isMade;
      return { isMade, isChanged: isChanged || isMade };
    },
    getByteCount: () => (texture?.getByteCount() ?? 0) + (colors?.getByteCount() ?? 0),
    destroy() {
      renderable?.dispose();
      target?.destroy();
      texture?.destroy();
      colors?.destroy();
    },
  };
}
