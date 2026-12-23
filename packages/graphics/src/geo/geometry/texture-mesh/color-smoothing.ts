/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { getInstanceMatrices } from '../transform-data.js';
import { setColorType } from '../color-data.js';
import { setEmissiveType } from '../emissive-data.js';
import { setOverpaintType } from '../overpaint-data.js';
import { setSubstanceType } from '../substance-data.js';
import { setTransparencyType } from '../transparency-data.js';
import { ValueCell } from '@molstar/core/util';
import { createComputeRenderable, type ComputeRenderable } from '@molstar/graphics/gl/renderable';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { RenderState } from '@molstar/graphics/gl/render-state';
import { isNullTexture, type Texture } from '@molstar/graphics/gl/texture';
import { ShaderCode } from '@molstar/graphics/gl/shader-code';
import {
  ValueSpec,
  AttributeSpec,
  UniformSpec,
  TextureSpec,
  type Values,
  DefineSpec,
} from '@molstar/graphics/gl/renderable/schema';
import { QuadSchema, QuadValues } from '@molstar/graphics/gl/compute/util';
import { Mat4, Vec2, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Box3D, type Sphere3D } from '@molstar/core/math/geometry';
import type { TextureMeshValues } from '@molstar/graphics/gl/renderable/texture-mesh';
import { TextureMesh } from './texture-mesh.js';
import { isTimingMode } from '@molstar/core/util/debug';
import {
  computeColorSmoothing,
  fitsSmoothingGridScratch,
  getSmoothingGridScratch,
  isComputeColorSmoothingSupported,
  type SmoothingColors,
  type SmoothingGridRange,
  writeSmoothingColors,
} from '@molstar/graphics/gl/compute/color-smoothing';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import { type DataArray, getDataTextureImage, releaseGpuData } from '@molstar/graphics/gl/renderable/util';
import { isComputeLayerSamplingSupported } from '@molstar/graphics/gl/compute/layer-sampling';
import {
  createGpuLayerData,
  type GpuLayerArenaVertices,
  type GpuLayerGrid,
  getRowReachedTest,
  getSplatInstances,
  getSplatPlacement,
} from '../mesh/color-smoothing.js';
import { createScratch } from '@molstar/graphics/gl/scratch';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';

/** the scratch resources of this module, per context (`gl/scratch.ts`) */
const ScratchTextures = createScratch<Texture>('texture-mesh/color-smoothing textures');

/** A context of compute kernels: where surfaces are smoothed per vertex (`isSmoothedPerVertex`) */
type GpuGraphics = GraphicsContext & { compute: ComputeContext };
const ScratchTargets = createScratch<RenderPassAttachments>('texture-mesh/color-smoothing targets');
const ScratchRenderables = createScratch<ComputeRenderable<any>>('texture-mesh/color-smoothing renderables');

export const ColorAccumulateSchema = {
  drawCount: ValueSpec('number'),
  instanceCount: ValueSpec('number'),
  stride: ValueSpec('number'),

  uGroupCount: UniformSpec('i', 'material'),

  aTransform: AttributeSpec('float32', 16, 1),
  aInstance: AttributeSpec('uint32', 1, 1),
  aSample: AttributeSpec('float32', 1, 0),

  uGeoTexDim: UniformSpec('v2', 'material'),
  tPosition: TextureSpec('texture', 'rgba', 'float', 'nearest', 'material'),
  tGroup: TextureSpec('texture', 'rgba', 'float', 'nearest', 'material'),

  uColorTexDim: UniformSpec('v2', 'material'),
  tColor: TextureSpec('texture', 'rgba', 'ubyte', 'nearest', 'material'),
  dColorType: DefineSpec('string', ['group', 'groupInstance', 'vertex', 'vertexInstance']),

  uCurrentSlice: UniformSpec('f'),
  uCurrentX: UniformSpec('f'),
  uCurrentY: UniformSpec('f'),
  uBboxMin: UniformSpec('v3', 'material'),
  uBboxSize: UniformSpec('v3', 'material'),
  uResolution: UniformSpec('f', 'material'),
};
export const ColorAccumulateShaderCode = ShaderCode('color-smoothing-accumulate', {
  drawBuffers: 'required',
});
type ColorAccumulateValues = Values<typeof ColorAccumulateSchema>;
const ColorAccumulateName = 'color-accumulate';
const ColorCountName = 'color-count';

interface AccumulateInput {
  /** an upper bound for vertices in the vertex arena (`arena`) */
  vertexCount: number;
  instanceCount: number;
  groupCount: number;
  transformBuffer: Float32Array;
  instanceBuffer: Uint32Array;
  positionTexture: Texture;
  groupTexture: Texture;
  /** the page table and positions of a surface in the vertex arena (WebGPU), instead of the textures; smoothed with
   * compute kernels */
  arena?: { table: StorageBuffer; tableBase: number; vertices: StorageBuffer; triangles: StorageBuffer };
  /** a texture (drawn into the grid, WebGL), the colors in a storage buffer with compute kernels (`arena`) */
  colorData: Texture | SmoothingColors;
  colorType: 'group' | 'groupInstance';
}

/** A box holding every untransformed vertex, see `TextureMesh['meta']['vertexBox']` */
function getVertexBox(values: TextureMeshValues) {
  return (values.meta.ref.value as TextureMesh['meta']).vertexBox;
}

/** The vertices in pages of the vertex arena, see `TextureMesh.arena` */
function getArena(values: TextureMeshValues): AccumulateInput['arena'] {
  const table = values.sIsoTable.ref.value;
  const vertices = values.sIsoVertices.ref.value;
  const tableBase = values.uIsoTableBase.ref.value;
  const triangles = values.isoIndices.ref.value as StorageBuffer | undefined;
  return values.dIsoArena.ref.value && table && vertices && triangles
    ? { table, tableBase, vertices, triangles }
    : undefined;
}

function getSampleBuffer(sampleCount: number, stride: number) {
  const sampleBuffer = new Float32Array(sampleCount);
  for (let i = 0; i < sampleCount; ++i) {
    sampleBuffer[i] = i * stride;
  }
  return sampleBuffer;
}

function getAccumulateRenderable(
  ctx: GraphicsContext,
  input: AccumulateInput & { colorData: Texture },
  box: Box3D,
  resolution: number,
  stride: number,
): ComputeRenderable<ColorAccumulateValues> {
  if (ScratchRenderables.get(ctx, ColorAccumulateName)) {
    const extent = Vec3.sub(Vec3(), box.max, box.min);
    const v = ScratchRenderables.get(ctx, ColorAccumulateName)!.values as ColorAccumulateValues;

    const sampleCount = Math.round(input.vertexCount / stride);
    if (sampleCount > v.drawCount.ref.value || stride !== v.stride.ref.value) {
      ValueCell.update(v.aSample, getSampleBuffer(sampleCount, stride));
    }

    ValueCell.updateIfChanged(v.drawCount, sampleCount);
    ValueCell.updateIfChanged(v.instanceCount, input.instanceCount);
    ValueCell.updateIfChanged(v.stride, stride);

    ValueCell.updateIfChanged(v.uGroupCount, input.groupCount);

    ValueCell.update(v.aTransform, input.transformBuffer);
    ValueCell.update(v.aInstance, input.instanceBuffer);

    ValueCell.update(
      v.uGeoTexDim,
      Vec2.set(v.uGeoTexDim.ref.value, input.positionTexture.getWidth(), input.positionTexture.getHeight()),
    );
    ValueCell.update(v.tPosition, input.positionTexture);
    ValueCell.update(v.tGroup, input.groupTexture);

    ValueCell.update(
      v.uColorTexDim,
      Vec2.set(v.uColorTexDim.ref.value, input.colorData.getWidth(), input.colorData.getHeight()),
    );
    ValueCell.update(v.tColor, input.colorData);
    ValueCell.updateIfChanged(v.dColorType, input.colorType);

    ValueCell.updateIfChanged(v.uCurrentSlice, 0);
    ValueCell.updateIfChanged(v.uCurrentX, 0);
    ValueCell.updateIfChanged(v.uCurrentY, 0);
    ValueCell.update(v.uBboxMin, box.min);
    ValueCell.update(v.uBboxSize, extent);
    ValueCell.updateIfChanged(v.uResolution, resolution);

    ScratchRenderables.get(ctx, ColorAccumulateName)!.update();
  } else {
    ScratchRenderables.set(ctx, createAccumulateRenderable(ctx, input, box, resolution, stride), ColorAccumulateName);
  }
  return ScratchRenderables.get(ctx, ColorAccumulateName)!;
}

function createAccumulateRenderable(
  ctx: GraphicsContext,
  input: AccumulateInput & { colorData: Texture },
  box: Box3D,
  resolution: number,
  stride: number,
) {
  const extent = Vec3.sub(Vec3(), box.max, box.min);
  const sampleCount = Math.round(input.vertexCount / stride);

  const values: ColorAccumulateValues = {
    drawCount: ValueCell.create(sampleCount),
    instanceCount: ValueCell.create(input.instanceCount),
    stride: ValueCell.create(stride),

    uGroupCount: ValueCell.create(input.groupCount),

    aTransform: ValueCell.create(input.transformBuffer),
    aInstance: ValueCell.create(input.instanceBuffer),
    aSample: ValueCell.create(getSampleBuffer(sampleCount, stride)),

    uGeoTexDim: ValueCell.create(Vec2.create(input.positionTexture.getWidth(), input.positionTexture.getHeight())),
    tPosition: ValueCell.create(input.positionTexture),
    tGroup: ValueCell.create(input.groupTexture),

    uColorTexDim: ValueCell.create(Vec2.create(input.colorData.getWidth(), input.colorData.getHeight())),
    tColor: ValueCell.create(input.colorData),
    dColorType: ValueCell.create(input.colorType),

    uCurrentSlice: ValueCell.create(0),
    uCurrentX: ValueCell.create(0),
    uCurrentY: ValueCell.create(0),
    uBboxMin: ValueCell.create(box.min),
    uBboxSize: ValueCell.create(extent),
    uResolution: ValueCell.create(resolution),
  };

  const schema = { ...ColorAccumulateSchema };
  const renderItem = ctx.createComputeRenderItem('points', ColorAccumulateShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

//

export const ColorNormalizeSchema = {
  ...QuadSchema,

  tColor: TextureSpec('texture', 'rgba', 'float', 'nearest'),
  tCount: TextureSpec('texture', 'r', 'float', 'nearest'),
  uTexSize: UniformSpec('v2'),
};
export const ColorNormalizeShaderCode = ShaderCode('normalize');
type ColorNormalizeValues = Values<typeof ColorNormalizeSchema>;
const ColorNormalizeName = 'color-normalize';

function getNormalizeRenderable(
  ctx: GraphicsContext,
  color: Texture,
  count: Texture,
): ComputeRenderable<ColorNormalizeValues> {
  if (ScratchRenderables.get(ctx, ColorNormalizeName)) {
    const v = ScratchRenderables.get(ctx, ColorNormalizeName)!.values as ColorNormalizeValues;

    ValueCell.update(v.tColor, color);
    ValueCell.update(v.tCount, count);
    ValueCell.update(v.uTexSize, Vec2.set(v.uTexSize.ref.value, color.getWidth(), color.getHeight()));

    ScratchRenderables.get(ctx, ColorNormalizeName)!.update();
  } else {
    ScratchRenderables.set(ctx, createColorNormalizeRenderable(ctx, color, count), ColorNormalizeName);
  }
  return ScratchRenderables.get(ctx, ColorNormalizeName)!;
}

function createColorNormalizeRenderable(ctx: GraphicsContext, color: Texture, count: Texture) {
  const values: ColorNormalizeValues = {
    ...QuadValues,
    tColor: ValueCell.create(color),
    tCount: ValueCell.create(count),
    uTexSize: ValueCell.create(Vec2.create(color.getWidth(), color.getHeight())),
  };

  const schema = { ...ColorNormalizeSchema };
  const renderItem = ctx.createComputeRenderItem('triangles', ColorNormalizeShaderCode, schema, values);

  return createComputeRenderable(renderItem, values);
}

//

function getTexture2dSize(gridDim: Vec3) {
  const area = gridDim[0] * gridDim[1] * gridDim[2];
  const squareDim = Math.sqrt(area);
  const powerOfTwoSize = Math.pow(2, Math.ceil(Math.log(squareDim) / Math.log(2)));

  let texDimX = 0;
  let texDimY = gridDim[1];
  let texRows = 1;
  let texCols = gridDim[2];
  if (powerOfTwoSize < gridDim[0] * gridDim[2]) {
    texCols = Math.floor(powerOfTwoSize / gridDim[0]);
    texRows = Math.ceil(gridDim[2] / texCols);
    texDimX = texCols * gridDim[0];
    texDimY *= texRows;
  } else {
    texDimX = gridDim[0] * gridDim[2];
  }
  // console.log(texDimX, texDimY, texDimY < powerOfTwoSize ? powerOfTwoSize : powerOfTwoSize * 2);
  return {
    texDimX,
    texDimY,
    texRows,
    texCols,
    powerOfTwoSize: texDimY < powerOfTwoSize ? powerOfTwoSize : powerOfTwoSize * 2,
  };
}

interface ColorSmoothingInput extends AccumulateInput {
  boundingSphere: Sphere3D;
  invariantBoundingSphere: Sphere3D;
  /** the layer as loaded into `colorData`, with `itemSize` values per element */
  layer?: { image: DataArray<Uint8Array>; itemSize: 4 | 1 };
  /** a box holding every untransformed vertex (`TextureMesh['meta']['vertexBox']`) */
  vertexBox?: Box3D;
}

/** The instances of `input` to draw into the grid: `transformBuffer`, `instanceBuffer` and `instanceCount` */
type SplatInstances = Pick<AccumulateInput, 'instanceCount' | 'transformBuffer' | 'instanceBuffer'>;

/**
 * The instances to draw into the grid (perf-audit 13/P1, see `getSplatInstances` of the mesh path): those whose layer
 * row is non-zero and those whose cells overlap a reached one's, in their order; every instance without `layer` or
 * `vertexBox`, and for non-instance types. The grid stays the one of every instance.
 *
 * Exact as on the mesh path: the cells of reached instances get every contribution, in the former order (instanced
 * draws are in instance order, the compute path's sums are fixed-point); the other cells get none and are 0, as
 * before (with the zero layer: 0 / weight; now 0 / 0, which the compute normalization writes as 0, and the point
 * sprite path is left out only where its normalization does, see `probeZeroWeightNormalization`). Single-channel layers (transparency, emissive) are exact in red,
 * the channel the shaders read: their `r` texture reads alpha 1, so the grid's alpha, which no shader reads, was 1
 * wherever any instance splatted and is now 0 where only left-out instances did. The vertices read groups from a
 * texture, which the CPU does not check: the groups of gaussian surfaces are in range or -1 (a cell whose voxel has no
 * atom, packed 0), which reads the last item of the row before; so that item counts for a row, and row 0 is always
 * reached.
 *
 * `region`: the reached instances' cells (`getSplatInstances`), where the compute path sums (the other cells 0, as
 * above); undefined where every instance is drawn for want of a layer or vertex box (all of the grid).
 */
export function getTextureMeshSplatInstances(
  input: ColorSmoothingInput,
  gridDim: Vec3,
  min: Vec3,
  scaleFactor: number,
): SplatInstances & { splatCount: number; region?: Float64Array } {
  const { instanceCount, transformBuffer, instanceBuffer, layer, vertexBox } = input;
  const all = { instanceCount, transformBuffer, instanceBuffer, splatCount: instanceCount };
  if (!input.colorType.endsWith('Instance') || !layer || !vertexBox) return all;

  const isRowReached = getRowReachedTest(layer.image.array, input.groupCount, layer.itemSize, 1);
  const { splat, region } = getSplatInstances(
    transformBuffer,
    vertexBox,
    instanceCount,
    true,
    (i) => isRowReached(instanceBuffer[i]),
    gridDim,
    min,
    scaleFactor,
    false,
  );
  let splatCount = 0;
  for (let i = 0; i < instanceCount; ++i) splatCount += splat[i];
  // none (not expected: row 0 is always reached, and the grid holds every instance) would bind empty buffers
  if (splatCount === 0) return all;
  if (splatCount === instanceCount) return { ...all, region };

  const transforms = new Float32Array(splatCount * 16);
  const instances = new Uint32Array(splatCount);
  for (let i = 0, k = 0; i < instanceCount; ++i) {
    if (!splat[i]) continue;
    transforms.set(transformBuffer.subarray(i * 16, i * 16 + 16), k * 16);
    instances[k] = instanceBuffer[i];
    k += 1;
  }
  return { instanceCount: splatCount, transformBuffer: transforms, instanceBuffer: instances, splatCount, region };
}

export type ColorSmoothingOptions = {
  resolution: number;
  stride: number;
};

/** The accumulation targets (weighted colors, weights) of the point sprite path, and the normalization's target */
function getAccumulateTargets(graphics: GraphicsContext) {
  const {
    resources,
    capabilities: { halfFloatRenderTarget, mixedAttachmentFormats },
  } = graphics;

  if (mixedAttachmentFormats) {
    if (!ScratchTextures.get(graphics, ColorAccumulateName)) {
      ScratchTextures.set(
        graphics,
        halfFloatRenderTarget
          ? resources.texture('image-float16', 'rgba', 'fp16', 'nearest')
          : resources.texture('image-float32', 'rgba', 'float', 'nearest'),
        ColorAccumulateName,
      );
    }

    if (!ScratchTextures.get(graphics, ColorCountName)) {
      ScratchTextures.set(graphics, resources.texture('image-float32', 'r', 'float', 'nearest'), ColorCountName);
    }
  } else {
    // webgl1 requires consistent bit plane counts
    // this is quite wasteful but good enough for medium size meshes

    if (!ScratchTextures.get(graphics, ColorAccumulateName)) {
      ScratchTextures.set(
        graphics,
        resources.texture('image-float32', 'rgba', 'float', 'nearest'),
        ColorAccumulateName,
      );
    }

    if (!ScratchTextures.get(graphics, ColorCountName)) {
      ScratchTextures.set(graphics, resources.texture('image-float32', 'rgba', 'float', 'nearest'), ColorCountName);
    }
  }

  const accumulateTexture = ScratchTextures.get(graphics, ColorAccumulateName)!;
  const countTexture = ScratchTextures.get(graphics, ColorCountName)!;
  const accumulate = ScratchTargets.getOrCreate(
    graphics,
    () => createRenderPassAttachments(resources, [accumulateTexture, countTexture]),
    ColorAccumulateName,
  );
  // its color the texture normalized into
  const normalize = ScratchTargets.getOrCreate(
    graphics,
    () => createRenderPassAttachments(resources, []),
    ColorNormalizeName,
  );
  return { accumulate, normalize, accumulateTexture, countTexture };
}

/** Per context: whether the point sprite path writes cells without weight as 0, once known */
const ZeroWeightProbes = new WeakMap<GraphicsContext, { result?: boolean; promise: Promise<boolean> }>();

/**
 * Whether the normalization of the point sprite path (WebGL, and WebGPU without compute kernels) writes a cell without
 * weight, 0 / 0, as 0 into its unorm texture: GLSL and the GL specs leave NaN to unorm undefined (D3D, Metal and Vulkan
 * give 0). Leaving out instances (`getTextureMeshSplatInstances`) turns cells their vertices read from 0 / weight into
 * 0 / 0, so it is only exact where this holds. Probed once per context, on a 1×1 target read back.
 */
export function probeZeroWeightNormalization(graphics: GraphicsContext): Promise<boolean> {
  let probe = ZeroWeightProbes.get(graphics);
  if (!probe) {
    const promise = runZeroWeightProbe(graphics).catch(() => false);
    const entry: { result?: boolean; promise: Promise<boolean> } = { promise };
    promise.then((result) => {
      entry.result = result;
    });
    ZeroWeightProbes.set(graphics, entry);
    probe = entry;
  }
  return probe.promise;
}

/** `probeZeroWeightNormalization` once its result is known; false (and the probe started) before */
function isZeroWeightNormalizedToZero(graphics: GraphicsContext) {
  const probe = ZeroWeightProbes.get(graphics);
  if (!probe) void probeZeroWeightNormalization(graphics);
  return probe?.result === true;
}

async function runZeroWeightProbe(graphics: GraphicsContext) {
  const { accumulate, normalize, accumulateTexture, countTexture } = getAccumulateTargets(graphics);
  accumulateTexture.define(1, 1);
  countTexture.define(1, 1);
  graphics.beginRenderPass(accumulate, { label: 'color smoothing probe clear' });
  graphics.setViewport(0, 0, 1, 1);
  graphics.setScissor(0, 0, 1, 1);
  graphics.clear({ color: [0, 0, 0, 0] });

  // as the normalization below: additive into a cleared rgba8 target
  const target = graphics.resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
  try {
    target.define(1, 1);
    const normalizeRenderable = getNormalizeRenderable(graphics, accumulateTexture, countTexture);
    graphics.setRenderState(RenderState.Additive);
    normalize.color = [target];
    graphics.beginRenderPass(normalize, { label: 'color smoothing probe' });
    graphics.setViewport(0, 0, 1, 1);
    graphics.setScissor(0, 0, 1, 1);
    graphics.clear({ color: [0, 0, 0, 0] });
    normalizeRenderable.render();
    // the probe's target goes: not named after it
    normalize.color = [];
    const { array } = await graphics.readTextureData(target);
    for (let i = 0; i < 4; ++i) if (array[i] !== 0) return false;
    return true;
  } finally {
    target.destroy();
  }
}

/** Grid of the smoothing: the box expanded by `1 + resolution`, two extra cells per axis */
export function getGridDim(box: Box3D, resolution: number) {
  const pad = 1 + resolution;
  const expandedBox = Box3D.expand(Box3D(), box, Vec3.create(pad, pad, pad));
  const gridDim = Box3D.size(Vec3(), Box3D.scale(Box3D(), expandedBox, 1 / resolution));
  Vec3.ceil(gridDim, gridDim);
  return Vec3.add(gridDim, gridDim, Vec3.create(2, 2, 2));
}

/**
 * `resolution`, coarsened in steps of 10% until the grid's 2d atlas `fits` (a texture of `maxTextureSize`, a storage
 * buffer of `maxStorageBufferSize`: larger grids would fail to allocate; WebGPU's limits are often below WebGL's)
 */
export function getFittingResolution(box: Box3D, resolution: number, fits: (gridDim: Vec3) => boolean) {
  while (!fits(getGridDim(box, resolution))) resolution *= 1.1;
  return resolution;
}

/** The grid of a smoothed layer of an arena surface in a storage buffer (`calcTextureMeshSmoothingGrid`) */
export interface TextureMeshSmoothingGrid {
  readonly grid: SmoothingGridRange;
  readonly gridDim: Vec3;
  readonly gridTexDim: Vec2;
  readonly gridTransform: Vec4;
  readonly type: 'volume' | 'volumeInstance';
}

/** The smoothed colors (or layer) of `input` into a grid texture (`texture` where given), see `smoothTextureMesh` */
export function calcTextureMeshColorSmoothing(
  input: ColorSmoothingInput,
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
  texture?: Texture,
) {
  // a texture of another context (e.g. before a backend switch) is not reused
  if (texture && !graphics.resources.ownsTexture(texture)) texture = undefined;
  const result = smoothTextureMesh(input, options, graphics, texture);
  return { ...result, texture: result.texture! };
}

/**
 * The smoothed colors (or layer) of `input` (a surface in the vertex arena, `arena`, its colors in a storage buffer)
 * into a grid in a storage buffer, the context's scratch (`getSmoothingGridScratch`): read by the commands recorded
 * next (`computeLayerSampling`), overwritten by the next grid recorded
 */
export function calcTextureMeshSmoothingGrid(
  input: ColorSmoothingInput & { arena: NonNullable<AccumulateInput['arena']>; colorData: SmoothingColors },
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
): TextureMeshSmoothingGrid {
  const result = smoothTextureMesh(input, options, graphics, 'buffer');
  return { ...result, grid: result.grid! };
}

/**
 * The grid of `input`'s smoothed colors: drawn into textures (WebGL), or with compute kernels where `arena` is given
 * (into `out`: a texture, or `'buffer'` the context's grid scratch)
 */
function smoothTextureMesh(
  input: ColorSmoothingInput,
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
  out: Texture | 'buffer' | undefined,
) {
  let texture = out === 'buffer' ? undefined : out;
  const { arena } = input;
  const useCompute = !!arena && isComputeColorSmoothingSupported(graphics);
  if (!useCompute && !graphics.capabilities.multipleRenderTargets) throw new Error('need multiple render targets');

  if (isTimingMode) graphics.timer.group('calcTextureMeshColorSmoothing');
  const { resources } = graphics;
  const { stride } = options;

  const isInstanceType = input.colorType.endsWith('Instance');
  const box = Box3D.fromSphere3D(Box3D(), isInstanceType ? input.boundingSphere : input.invariantBoundingSphere);
  const { maxTextureSize } = resources.limits;
  const bufferCompute = out === 'buffer' && useCompute ? graphics.compute : undefined;
  const resolution = getFittingResolution(box, options.resolution, (gridDim) => {
    const { texDimX, texDimY } = getTexture2dSize(gridDim);
    if (Math.max(texDimX, texDimY) > maxTextureSize) return false;
    return !bufferCompute || fitsSmoothingGridScratch(bufferCompute, texDimX, texDimY);
  });
  const pad = 1 + resolution;
  const expandedBox = Box3D.expand(Box3D(), box, Vec3.create(pad, pad, pad));

  if (!isInstanceType) {
    input.instanceCount = 1;
    input.instanceBuffer = new Uint32Array([0]);
    input.transformBuffer = new Float32Array(Mat4.id);
  }

  const scaleFactor = 1 / resolution;
  const gridDim = getGridDim(box, resolution);
  const { min } = expandedBox;
  // the grid spans every instance, also where the layer is zero: the shaders read it without a bounds check
  // (`texture3dFrom2dLinear` in WebGL and WebGPU), so a point beyond a smaller grid would read another slice; the point
  // sprite path leaves out instances only where 0 / 0 is written as 0
  const leaveOut = useCompute || isZeroWeightNormalizedToZero(graphics);
  const subset = getTextureMeshSplatInstances(
    leaveOut ? input : { ...input, layer: undefined },
    gridDim,
    min,
    scaleFactor,
  );
  const { instanceCount, transformBuffer, instanceBuffer } = subset;
  const samples = { ...input, instanceCount, transformBuffer, instanceBuffer };

  const [dx, dy, dz] = gridDim;
  const { texDimX: width, texDimY: height, texCols } = getTexture2dSize(gridDim);
  // console.log({ width, height, texCols, gridDim, resolution });
  const gridTransform = Vec4.create(min[0], min[1], min[2], scaleFactor);
  const type: 'volume' | 'volumeInstance' = isInstanceType ? 'volumeInstance' : 'volume';

  if (useCompute) {
    const grid = out === 'buffer' ? getSmoothingGridScratch(graphics.compute, width, height) : undefined;
    if (!grid && (!texture || isNullTexture(texture))) {
      texture = resources.texture('image-uint8', 'rgba', 'ubyte', 'linear');
    }
    const bboxSize = Box3D.size(Vec3(), expandedBox);
    // the sums over the reached instances' cells, not the whole grid (the other cells 0)
    computeColorSmoothing(
      graphics.compute,
      { ...samples, colorData: samples.colorData as SmoothingColors, arena, stride },
      { gridDim, texCols, width, height, bboxMin: min, bboxSize, resolution, region: subset.region },
      grid ?? texture!,
    );
    if (isTimingMode) graphics.timer.groupEnd('calcTextureMeshColorSmoothing');
    return { texture, grid, gridDim, gridTexDim: Vec2.create(width, height), gridTransform, type };
  }
  if (out === 'buffer') throw new Error('a smoothing grid in a buffer needs compute kernels');

  const { accumulate, normalize, accumulateTexture, countTexture } = getAccumulateTargets(graphics);
  accumulateTexture.define(width, height);
  countTexture.define(width, height);

  const accumulateRenderable = getAccumulateRenderable(
    graphics,
    { ...samples, colorData: samples.colorData as Texture },
    expandedBox,
    resolution,
    stride,
  );

  graphics.beginRenderPass(accumulate, { label: 'color accumulate' });

  const { uCurrentSlice, uCurrentX, uCurrentY } = accumulateRenderable.values;

  graphics.setRenderState(RenderState.Additive);
  graphics.setViewport(0, 0, width, height);
  graphics.setScissor(0, 0, width, height);
  graphics.clear({ color: [0, 0, 0, 0] });
  ValueCell.update(uCurrentY, 0);
  let currCol = 0;
  let currY = 0;
  let currX = 0;
  for (let i = 0; i < dz; ++i) {
    if (currCol >= texCols) {
      currCol -= texCols;
      currY += dy;
      currX = 0;
      ValueCell.update(uCurrentY, currY);
    }
    // console.log({ i, currX, currY });
    ValueCell.update(uCurrentX, currX);
    ValueCell.update(uCurrentSlice, i);
    // tiles at texel rows from the bottom (`uCurrentY`), rectangles have a top-left origin
    const tileY = height - currY - dy;
    graphics.setViewport(currX, tileY, dx, dy);
    graphics.setScissor(currX, tileY, dx, dy);
    accumulateRenderable.render();
    ++currCol;
    currX += dx;
  }

  // normalize

  if (!texture || isNullTexture(texture)) {
    texture = resources.texture('image-uint8', 'rgba', 'ubyte', 'linear');
  }
  texture.define(width, height);

  const normalizeRenderable = getNormalizeRenderable(graphics, accumulateTexture, countTexture);

  graphics.setRenderState(RenderState.Additive);
  normalize.color = [texture];
  graphics.beginRenderPass(normalize, { label: 'color normalize' });
  graphics.setViewport(0, 0, width, height);
  graphics.setScissor(0, 0, width, height);
  graphics.clear({ color: [0, 0, 0, 0] });
  normalizeRenderable.render();

  if (isTimingMode) graphics.timer.groupEnd('calcTextureMeshColorSmoothing');

  // printTextureImage(readTexture(webgl, texture), { scale: 0.75, id: `${texture.id}` });

  return { texture, grid: undefined, gridDim, gridTexDim: Vec2.create(width, height), gridTransform, type };
}

//

const ColorSmoothingColorName = 'color-smoothing-color';
const ColorSmoothingRgbaName = 'color-smoothing-rgba';
const ColorSmoothingAlphaName = 'color-smoothing-alpha';

function isSupportedColorType(x: string): x is 'group' | 'groupInstance' {
  return x === 'group' || x === 'groupInstance';
}

/**
 * Runs `run` again when the vertices of the texture mesh changed after it ran (extracted again, or more than its upper
 * bound, see `computeTextureMeshIsosurface`): smoothing samples the vertices, which were incomplete before
 */
function setReextractionHandler(values: TextureMeshValues, key: string, run: () => void) {
  (values.meta.ref.value as TextureMesh['meta']).arena.setReextractionHandler(key, run);
}

/**
 * Whether `graphics` smooths the surfaces in the vertex arena per vertex (`isSmoothedPerVertex`): its kernels of the
 * splat and of the sampling
 */
export function isArenaSmoothingPerVertex(graphics: GraphicsContext) {
  return isComputeColorSmoothingSupported(graphics) && isComputeLayerSamplingSupported(graphics);
}

/**
 * Whether the smoothed data of `values` is sampled per vertex on the GPU (`createGpuLayerData`: `vertex` and
 * `vertexInstance` data by a vertex's index in its surface): drawn from the vertex arena, with compute kernels
 */
function isSmoothedPerVertex(values: TextureMeshValues, graphics: GraphicsContext) {
  return !!getArena(values) && isArenaSmoothingPerVertex(graphics);
}

/** The vertices of the arena surface of `values` for its data sampled per vertex, as they are at a write */
function getArenaVertices(values: TextureMeshValues): GpuLayerArenaVertices {
  return {
    vertexCount: values.uIsoVertexCapacity.ref.value,
    vertices: () => {
      const table = values.sIsoTable.ref.value;
      const vertices = values.sIsoVertices.ref.value;
      if (!values.dIsoArena.ref.value || !table || !vertices) return;
      return { table, tableBase: values.uIsoTableBase.ref.value, vertices };
    },
  };
}

/**
 * `source`, the colors (or layer) a splat reads: on the GPU (`arena` and compute kernels) written for the splats of
 * this submission (`writeSmoothingColors`); otherwise loaded into the scratch texture `name` of `graphics`
 */
function loadLayerColors(
  graphics: GraphicsContext,
  name: string,
  source: DataArray<Uint8Array>,
  itemSize: 1 | 4,
  arena: AccumulateInput['arena'],
): Texture | SmoothingColors {
  if (arena && isComputeColorSmoothingSupported(graphics))
    return writeSmoothingColors(graphics.compute, source, itemSize);
  let texture = ScratchTextures.get(graphics, name);
  if (!texture) {
    texture = graphics.resources.texture('image-uint8', itemSize === 4 ? 'rgba' : 'r', 'ubyte', 'nearest');
    ScratchTextures.set(graphics, texture, name);
  }
  texture.load(getDataTextureImage(source, itemSize));
  return texture;
}

/**
 * The splat of a surface's colors (or layer) `source` with the inputs of its run (`input`) into a grid texture
 * (`texture` where given), its colors loaded for it (`loadLayerColors`): at `arena` (undefined: by its textures, WebGL)
 */
function createSplat(
  graphics: GraphicsContext,
  name: string,
  source: DataArray<Uint8Array>,
  itemSize: 1 | 4,
  input: Omit<ColorSmoothingInput, 'arena' | 'colorData'>,
  options: ColorSmoothingOptions,
) {
  return (arena: AccumulateInput['arena'], texture?: Texture) => {
    const colorData = loadLayerColors(graphics, name, source, itemSize, arena);
    return calcTextureMeshColorSmoothing({ ...input, arena, colorData }, options, graphics, texture);
  };
}

/**
 * The grid of a smoothed layer of an arena surface for its data written on the GPU (`createGpuLayerData`), recorded at
 * each write: the splat of the run's inputs on the GPU, where alone its vertices are, as they are in the arena then,
 * into the context's grid scratch (`calcTextureMeshSmoothingGrid`); undefined where no longer drawn from the arena
 */
function createArenaGridSplat(
  values: TextureMeshValues,
  graphics: GraphicsContext & { compute: ComputeContext },
  source: DataArray<Uint8Array>,
  itemSize: 1 | 4,
  input: Omit<ColorSmoothingInput, 'arena' | 'colorData'>,
  options: ColorSmoothingOptions,
): () => GpuLayerGrid | undefined {
  // placed as the sampling's copy of the matrices (`createGpuLayerData`), not as the values' transforms are later
  input = getSplatPlacement(input);
  return () => {
    const arena = getArena(values);
    if (!arena) return;
    const colorData = writeSmoothingColors(graphics.compute, source, itemSize);
    const { grid, gridDim, gridTexDim, gridTransform } = calcTextureMeshSmoothingGrid(
      { ...input, arena, colorData },
      options,
      graphics,
    );
    return { grid, gridDim, gridTexDim, gridTransform };
  };
}

/**
 * The cells of `values` as they are now (its own and those it inherits): what a smoothing's writes read at each run, as
 * `values` may hold another's later (the values a merged segment was made with are its part's shared values when it
 * founds the part, which `bindShared` binds to another segment's cells once its part is split or reordered)
 */
function getCurrentCells(values: TextureMeshValues): TextureMeshValues {
  const cells: { [k: string]: unknown } = {};
  for (const k in values) cells[k] = (values as unknown as { [k: string]: unknown })[k];
  return cells as unknown as TextureMeshValues;
}

export function applyTextureMeshColorSmoothing(
  values: TextureMeshValues,
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
  colorTexture?: Texture,
) {
  if (!isSupportedColorType(values.colorType.ref.value)) return;
  const type = values.colorType.ref.value;
  values = getCurrentCells(values);
  // the colors by group: `tColor` the data sampled from them once smoothed per vertex
  const source = values.tColor.ref.value;
  /** the data sampled per vertex last, while it is the colors' */
  let written: DataArray<Uint8Array> | undefined;

  const run = () => {
    const tripled = { ...options, stride: options.stride * 3 }; // triple because TextureMesh is never indexed (no elements buffer)
    const perVertex = isSmoothedPerVertex(values, graphics);

    const input = {
      vertexCount: values.uVertexCount.ref.value,
      instanceCount: values.uInstanceCount.ref.value,
      groupCount: values.uGroupCount.ref.value,
      transformBuffer: getInstanceMatrices(values),
      instanceBuffer: values.aInstance.ref.value,
      positionTexture: values.tPosition.ref.value,
      groupTexture: values.tGroup.ref.value,
      colorType: type,
      boundingSphere: values.boundingSphere.ref.value,
      invariantBoundingSphere: values.invariantBoundingSphere.ref.value,
      // no layer: base colors (alpha 255) reach every instance
    };
    if (perVertex) {
      // sampled at each vertex into data by vertex (and instance), merged as the CPU meshes' (no grid bound); the
      // splat recorded at each write, right before its sampling (no grid held)
      const perInstance = type === 'groupInstance';
      const previous = written;
      const splat = createArenaGridSplat(values, graphics as GpuGraphics, source, 4, input, tripled);
      written = createGpuLayerData(values, splat, 4, graphics, source, perInstance, getArenaVertices(values));
      setColorType(values, perInstance ? 'vertexInstance' : 'vertex');
      ValueCell.update(values.tColor, written);
      releaseGpuData(previous);
      return;
    }
    const splat = createSplat(graphics, ColorSmoothingColorName, source, 4, input, tripled);
    const smoothingData = splat(getArena(values), colorTexture);
    // reused when run again
    colorTexture = smoothingData.texture;
    setColorType(values, smoothingData.type);
    ValueCell.update(values.tColorGrid, smoothingData.texture);
    ValueCell.update(values.uColorGridTexDim, smoothingData.gridTexDim);
    ValueCell.update(values.uColorGridDim, smoothingData.gridDim);
    ValueCell.update(values.uColorGridTransform, smoothingData.gridTransform);
  };
  run();
  // unless no longer smoothed: its grid's type, or its data sampled per vertex still the colors
  setReextractionHandler(values, 'color', () => {
    if (values.colorType.ref.value.startsWith('volume') || (written && values.tColor.ref.value === written)) run();
  });
}

/** A layer's cells of the values of a texture mesh, for `applyLayerSmoothing` */
interface LayerCells {
  /** its key of the re-extraction handlers */
  readonly key: 'overpaint' | 'transparency' | 'emissive' | 'substance';
  readonly itemSize: 1 | 4;
  readonly data: ValueCell<DataArray<Uint8Array>>;
  readonly type: ValueCell<string>;
  readonly setType: (type: 'volumeInstance' | 'vertexInstance') => void;
  readonly grid: ValueCell<Texture>;
  readonly gridTexDim: ValueCell<Vec2>;
  readonly gridDim: ValueCell<Vec3>;
  readonly gridTransform: ValueCell<Vec4>;
}

/**
 * A layer smoothed (by instance, `groupInstance`): into a grid sampled by the fragments, or where smoothed per vertex
 * (`isSmoothedPerVertex`) sampled at the vertices into `vertexInstance` data written on the GPU, as the colors
 */
function applyLayerSmoothing(
  values: TextureMeshValues,
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
  colorTexture: Texture | undefined,
  layer: LayerCells,
) {
  if (layer.type.ref.value !== 'groupInstance') return;
  values = getCurrentCells(values);
  const { itemSize } = layer;
  // the layer by group and instance: its data sampled from them once smoothed per vertex
  const source = layer.data.ref.value;
  /** the data sampled per vertex last, while it is the layer's */
  let written: DataArray<Uint8Array> | undefined;

  const run = () => {
    const tripled = { ...options, stride: options.stride * 3 }; // triple because TextureMesh is never indexed (no elements buffer)
    const perVertex = isSmoothedPerVertex(values, graphics);
    const name = itemSize === 4 ? ColorSmoothingRgbaName : ColorSmoothingAlphaName;

    const input = {
      vertexCount: values.uVertexCount.ref.value,
      instanceCount: values.uInstanceCount.ref.value,
      groupCount: values.uGroupCount.ref.value,
      transformBuffer: getInstanceMatrices(values),
      instanceBuffer: values.aInstance.ref.value,
      positionTexture: values.tPosition.ref.value,
      groupTexture: values.tGroup.ref.value,
      colorType: 'groupInstance' as const,
      boundingSphere: values.boundingSphere.ref.value,
      invariantBoundingSphere: values.invariantBoundingSphere.ref.value,
      layer: { image: source, itemSize },
      vertexBox: getVertexBox(values),
    };
    if (perVertex) {
      // sampled at each vertex of every instance (the grid spans them all: those not reached read its zeros); the
      // splat recorded at each write, right before its sampling (no grid held)
      const previous = written;
      const splat = createArenaGridSplat(values, graphics as GpuGraphics, source, itemSize, input, tripled);
      written = createGpuLayerData(values, splat, itemSize, graphics, source, true, getArenaVertices(values));
      layer.setType('vertexInstance');
      ValueCell.update(layer.data, written);
      releaseGpuData(previous);
      return;
    }
    const splat = createSplat(graphics, name, source, itemSize, input, tripled);
    const smoothingData = splat(getArena(values), colorTexture);
    // reused when run again
    colorTexture = smoothingData.texture;
    layer.setType('volumeInstance');
    ValueCell.update(layer.grid, smoothingData.texture);
    ValueCell.update(layer.gridTexDim, smoothingData.gridTexDim);
    ValueCell.update(layer.gridDim, smoothingData.gridDim);
    ValueCell.update(layer.gridTransform, smoothingData.gridTransform);
  };
  run();
  // unless no longer smoothed: its grid's type, or its data sampled per vertex still the layer's
  setReextractionHandler(values, layer.key, () => {
    if (layer.type.ref.value.startsWith('volume') || (written && layer.data.ref.value === written)) run();
  });
}

export function applyTextureMeshOverpaintSmoothing(
  values: TextureMeshValues,
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
  colorTexture?: Texture,
) {
  applyLayerSmoothing(values, options, graphics, colorTexture, {
    key: 'overpaint',
    itemSize: 4,
    data: values.tOverpaint,
    type: values.overpaintType,
    setType: (type) => setOverpaintType(values, type),
    grid: values.tOverpaintGrid,
    gridTexDim: values.uOverpaintGridTexDim,
    gridDim: values.uOverpaintGridDim,
    gridTransform: values.uOverpaintGridTransform,
  });
}

export function applyTextureMeshTransparencySmoothing(
  values: TextureMeshValues,
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
  colorTexture?: Texture,
) {
  applyLayerSmoothing(values, options, graphics, colorTexture, {
    key: 'transparency',
    itemSize: 1,
    data: values.tTransparency,
    type: values.transparencyType,
    setType: (type) => setTransparencyType(values, type),
    grid: values.tTransparencyGrid,
    gridTexDim: values.uTransparencyGridTexDim,
    gridDim: values.uTransparencyGridDim,
    gridTransform: values.uTransparencyGridTransform,
  });
}

export function applyTextureMeshEmissiveSmoothing(
  values: TextureMeshValues,
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
  colorTexture?: Texture,
) {
  applyLayerSmoothing(values, options, graphics, colorTexture, {
    key: 'emissive',
    itemSize: 1,
    data: values.tEmissive,
    type: values.emissiveType,
    setType: (type) => setEmissiveType(values, type),
    grid: values.tEmissiveGrid,
    gridTexDim: values.uEmissiveGridTexDim,
    gridDim: values.uEmissiveGridDim,
    gridTransform: values.uEmissiveGridTransform,
  });
}

export function applyTextureMeshSubstanceSmoothing(
  values: TextureMeshValues,
  options: ColorSmoothingOptions,
  graphics: GraphicsContext,
  colorTexture?: Texture,
) {
  applyLayerSmoothing(values, options, graphics, colorTexture, {
    key: 'substance',
    itemSize: 4,
    data: values.tSubstance,
    type: values.substanceType,
    setType: (type) => setSubstanceType(values, type),
    grid: values.tSubstanceGrid,
    gridTexDim: values.uSubstanceGridTexDim,
    gridDim: values.uSubstanceGridDim,
    gridTransform: values.uSubstanceGridTransform,
  });
}
