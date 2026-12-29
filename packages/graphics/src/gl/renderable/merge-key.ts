/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type TransformValues, writeAffineRowsRange } from '../transform-parts.js';
import { OctNormalItemSize } from '../oct-normals.js';
import { ValueCell } from '@molstar/core/util';
import { Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { getMergeLodKey } from './merge-lod-key.js';

import { type RenderableSchema, type RenderableValues, type BaseValues } from './schema.js';
import { SpheresSchema } from './spheres.js';
import { MeshSchema } from './mesh.js';
import { TextureMeshSchema } from './texture-mesh.js';
import { CylindersSchema } from './cylinders.js';
import { TubesSchema } from './tubes.js';
import { LinesSchema } from './lines.js';
import { PointsSchema } from './points.js';
import {
  SpheresShaderCode,
  MeshShaderCode,
  CylindersShaderCode,
  TubesShaderCode,
  LinesShaderCode,
  PointsShaderCode,
  type ShaderCode,
} from '../shader-code.js';
import type { DrawMode } from '../render-item.js';
import type { GraphicsContext } from '../context.js';

import {
  CellCullKernel,
  CellCullSchema,
  CullArgsKernel,
  CullArgsSchema,
  InstanceCopyKernel,
  InstanceCopySchema,
} from '../compute/cell-cull.js';
import { type LodLevelsValue, LodWholeCount } from '../renderable.js';
import { isSiteColorTable, SiteTypeBytes } from './site-color.js';

// What can merge (`merged.ts`): a member's record, a type's descriptor (its schema, shader, textures and their
// granularity), the merge key, and whether values merge.

export type MergeableValues = RenderableValues & BaseValues;

/** The cells of a member a merged object reads (`MergeRecord`), named; with them its geometry and layers by key */
export const MergeRecordKeys = [
  'instanceCount',
  'uGroupCount',
  'uVertexCount',
  'drawCount',
  'aTransform',
  'aInstance',
  'boundingSphere',
  'invariantBoundingSphere',
  'instanceGrid',
  'instanceCellSize',
  'markerStatus',
  'markerAverage',
  'markerType',
  'transparencyAverage',
  'transparencyMin',
  'emissiveAverage',
  'wiggleAverage',
  'hasReflection',
] as const;

/** The cells of a member a merged object reads where its values have them (`MergeRecord`) */
export const MergeRecordOptionalKeys = [
  'sizeType',
  'tSize',
  'tSiteColor',
  'tSiteType',
  'instancePoses',
  'lodLevels',
  'padding',
  'uSiteOrigin',
  'uSiteScale',
  'markerInstanceCounts',
  'markedInstanceCount',
  // a surface in the vertex arena: its page table's first word in the arena's table buffer (the segment data's), the
  // vertices of its table (its data's by vertex, `getDataVertexCount`), its draw arguments (the count read back: what
  // its segment draws, `Merged.drawnCounts`)
  'uIsoTableBase',
  'uIsoVertexCapacity',
  'drawIndirect',
] as const;

/**
 * What a merged object reads of a member (`createMergedValues`, its renderable and cullers): its counts, instances,
 * bounds, grid, levels, markers' and layers' aggregates, and by key its geometry (the type's vertex attributes,
 * `elements`) and layers (the merged textures). A member's values are its record (a record view,
 * `createMergedRenderObject`); what all members share (defines, uniforms, props, the clip) is the object's shared values, not a member's
 */
export type MergeRecord = Pick<BaseValues, (typeof MergeRecordKeys)[number]> & {
  readonly [key: string]: ValueCell<any> | undefined;
};

/**
 * The cells of a segment its own beside its record's (`MergeRecordKeys`, `getMergeRecordKeys`): what differs by segment
 * but the merged object does not read (it has its own, `createMergedValues`): its instance count's uniform, its
 * invariant sphere's, its geometry's meta (meshes), its transform's (read back by the transform writers,
 * `createUnitsTransform`, `Visual.setTransform`). A record's prototype is its part's shared values: a segment's writes
 * of a cell not its own would land in them, the last segment's value then every segment's (a member view's,
 * `getMergedMembers`: the geometry export)
 */
export const MergeSegmentKeys = [
  'uInstanceCount',
  'uInvariantBoundingSphere',
  'meta',
  'transform',
  'extraTransform',
  'hasExtraTransform',
] as const;

/**
 * The keys a segment of a merged object of `type` owns (`MergeRecordKeys`, `MergeSegmentKeys`), of those `values` has;
 * the rest its part's shared values'
 */
export function getMergeSegmentKeys(type: MergedType, values: MergeableValues): string[] {
  const keys = getMergeRecordKeys(type, values);
  for (const k of MergeSegmentKeys) if (values[k] !== undefined && !keys.includes(k)) keys.push(k);
  return keys;
}

export const MergedTypes = ['spheres', 'mesh', 'cylinders', 'tubes', 'lines', 'points', 'texture-mesh'] as const;

/**
 * Vec4s per instance of merged instance data read by index (the WebGL2 `dInstanceData` texture): the transform's rows,
 * the instance and its segment's index (the integers as their bits, `floatBitsToUint`, `floatBitsToInt`: exact past
 * 2^24). The segments' groups (`aSegment.xyz`, the same for each instance of a segment) in a table
 * after the instances, a slot each (its first vec4): 64 bytes an instance (80 with the groups per instance)
 */
export const InstanceDataVec4s = 4;

/** The segments of merged `values`' instances: the largest segment index + 1 */
export function getInstanceDataSegmentCount(values: RenderableValues) {
  // an object not merged (an expanded one, `dInstanceExpansion`): none
  if (!values.aSegment) return 0;
  const count: number = values.instanceCount.ref.value;
  const segment = values.aSegment.ref.value as Int32Array;
  let max = -1;
  for (let i = 0; i < count; ++i) if (segment[i * 4 + 3] > max) max = segment[i * 4 + 3];
  return max + 1;
}

/**
 * Packs the instance data of the instances `first` to `first + count` of merged `values` into `out` (slots of
 * `InstanceDataVec4s` vec4s): per instance its transform's rows and (instance, segment index); per segment of these
 * instances, at slot `segmentSlot` + its index, its groups (`aSegment.xyz`)
 */
export function packInstanceData(
  values: RenderableValues,
  out: Float32Array,
  first: number,
  count: number,
  segmentSlot: number,
) {
  const instance = values.aInstance.ref.value as Uint32Array;
  // an expanded object's: per instance its template particle (`expansionLocals`), the third word
  const locals = values.expansionLocals?.ref.value as Uint32Array | undefined;
  // an object not merged (an expanded one, `dInstanceExpansion`): its instances' alone
  const segment = values.aSegment?.ref.value as Int32Array | undefined;
  const bits = new Uint32Array(out.buffer, out.byteOffset, out.length);
  const signed = new Int32Array(out.buffer, out.byteOffset, out.length);
  const stride = InstanceDataVec4s * 4;
  // the transform's rows (`affine-rows.ts`, by the encoding), the instance and its segment's index
  writeAffineRowsRange(values as unknown as TransformValues, first, count, out, 0, stride);
  for (let k = 0; k < count; ++k) {
    const i = first + k;
    const o = k * stride;
    bits[o + 12] = instance[i];
    if (locals) bits[o + 14] = locals[i];
    else out[o + 14] = 0;
    out[o + 15] = 0;
    if (!segment) {
      signed[o + 13] = 0;
      continue;
    }
    const s = segment[i * 4 + 3];
    signed[o + 13] = s;
    // its segment's groups, the same from each of its instances
    const t = (segmentSlot + s) * stride;
    signed[t] = segment[i * 4];
    signed[t + 1] = segment[i * 4 + 1];
    signed[t + 2] = segment[i * 4 + 2];
    signed[t + 3] = 0;
  }
}
export type MergedType = (typeof MergedTypes)[number];

export function isMergeableType(type: string): type is MergedType {
  return MergedTypes.includes(type as MergedType);
}

//

/** `table`: a member's own entries packed after the members' before (spheres' `siteType` sizes, a table by type) */
type Granularity = 'instance' | 'group' | 'groupInstance' | 'vertex' | 'vertexInstance' | 'item' | 'table' | 'none';

export type MergedTexSpec = {
  tex: string;
  itemSize: number;
  float?: boolean;
  /** int16 components (`rgba16i`: spheres' quantized centers) */
  int16?: boolean;
  granularity: (v: MergeableValues) => Granularity;
  /** texel count multiplier, e.g. for dual colors */
  factor?: (v: MergeableValues) => number;
  /**
   * whether its table is read by the segment's index (a member's texel at its index: `ColorTypeIndex` 'object'), not
   * by a base in the segment's data: merged by member, never by allocation (`isAllocTexture`)
   */
  bySegment?: (v: MergeableValues) => boolean;
};

/** The array type of the layer of `spec` */
export function getTexArrayCtor(spec: MergedTexSpec) {
  return spec.float ? Float32Array : spec.int16 ? Int16Array : Uint8Array;
}

const getSiteColorType = (v: MergeableValues) => (v as { dSiteColor?: ValueCell<string> }).dSiteColor?.ref.value;
const getListColorLevels = (v: MergeableValues, key: 'dTargetColorLevels' | 'dCopyColorLevels') =>
  (v as { [k in typeof key]?: ValueCell<number> })[key]?.ref.value ?? 0;

/**
 * The colors by group (`SiteColorSchema`): a table by type (a member's packed after the others', its first texel in its
 * segment data, `siteColorTableBases`; its count its texels, of all levels) or a texel a group (one color, no levels)
 */
const SiteColorTexSpecs: MergedTexSpec[] = [
  {
    tex: 'tSiteColor',
    itemSize: 4,
    granularity: (v) => {
      const type = getSiteColorType(v);
      return isSiteColorTable(type) ? 'table' : type === 'group' ? 'group' : 'none';
    },
  },
  {
    tex: 'tSiteType',
    itemSize: 1,
    granularity: (v) => (getSiteColorType(v) === 'groupType' ? 'group' : 'none'),
    factor: () => SiteTypeBytes,
  },
  {
    tex: 'tTargetColor',
    itemSize: 4,
    // its texels, of all levels, by the segment
    granularity: (v) => (getListColorLevels(v, 'dTargetColorLevels') > 0 ? 'table' : 'none'),
    bySegment: (v) => getListColorLevels(v, 'dTargetColorLevels') > 0,
  },
  {
    tex: 'tCopyColor',
    itemSize: 4,
    granularity: (v) => (getListColorLevels(v, 'dCopyColorLevels') > 0 ? 'instance' : 'none'),
    factor: (v) => Math.max(1, getListColorLevels(v, 'dCopyColorLevels')),
  },
];

/** Whether spheres' values draw quantized centers (`dSites`): their `tSite` merged, else `tPositionGroup` */
/** a page store's `aInstance`: none (its ids its culled poses') */
export const EmptyInstances = new Uint32Array(0);

const hasSites = (v: MergeableValues) => !!(v as { dSites?: ValueCell<boolean> }).dSites?.ref.value;
const hasCylinderSites = (v: MergeableValues) =>
  !!(v as { dCylinderSites?: ValueCell<boolean> }).dCylinderSites?.ref.value;

function pickGranularity(type: string): Granularity {
  switch (type) {
    case 'instance':
      return 'instance';
    case 'group':
      return 'group';
    case 'groupInstance':
      return 'groupInstance';
    case 'vertex':
      return 'vertex';
    case 'vertexInstance':
      return 'vertexInstance';
    case 'siteType':
    // a texel a member: packed in order, member i's at i (its segment, `ColorTypeIndex` 'object')
    case 'object':
      return 'table';
    default:
      return 'none';
  }
}

/** The layers a source may hold while off (`MergedInstanceSource.layers`): on later by their define alone */
export const SourceOptionalLayers = new Set([
  'tOverpaint',
  'tTransparency',
  'tClipping',
  'tEmissive',
  'tSubstance',
  'tWiggle',
]);

export const BaseTexSpecs: MergedTexSpec[] = [
  {
    tex: 'tColor',

    itemSize: 4,
    granularity: (v) => pickGranularity(v.colorType.ref.value),
    // two colors a group (`dDualColor`), as the shaders read them: by another granularity one
    factor: (v) => (v.dDualColor?.ref.value && String(v.colorType.ref.value).startsWith('group') ? 2 : 1),
    bySegment: (v) => v.colorType.ref.value === 'object',
  },
  { tex: 'tSize', itemSize: 4, granularity: (v) => pickGranularity(v.sizeType.ref.value) },
  { tex: 'tMarker', itemSize: 1, granularity: (v) => pickGranularity(v.markerType.ref.value) },
  {
    tex: 'tOverpaint',

    itemSize: 4,
    granularity: (v) => (v.dOverpaint.ref.value ? pickGranularity(v.overpaintType.ref.value) : 'none'),
  },
  {
    tex: 'tTransparency',

    itemSize: 1,
    granularity: (v) => (v.dTransparency.ref.value ? pickGranularity(v.transparencyType.ref.value) : 'none'),
  },
  {
    tex: 'tEmissive',

    itemSize: 1,
    granularity: (v) => (v.dEmissive.ref.value ? pickGranularity(v.emissiveType.ref.value) : 'none'),
  },
  {
    tex: 'tSubstance',

    itemSize: 4,
    granularity: (v) => (v.dSubstance.ref.value ? pickGranularity(v.substanceType.ref.value) : 'none'),
  },
  {
    tex: 'tClipping',

    itemSize: 1,
    granularity: (v) => (v.dClipping.ref.value ? pickGranularity(v.clippingType.ref.value) : 'none'),
  },
  {
    tex: 'tWiggle',

    itemSize: 1,
    granularity: (v) => (v.dWiggle.ref.value ? pickGranularity(v.wiggleType.ref.value) : 'none'),
  },
];

export type VertexAttribute = {
  key: string;
  itemSize: number;
  ctor: Float32ArrayConstructor | Uint32ArrayConstructor | Int32ArrayConstructor;
};

function getVertexAttributes(schema: RenderableSchema): VertexAttribute[] {
  const ret: VertexAttribute[] = [];
  for (const k of Object.keys(schema)) {
    const spec = schema[k];
    // `aVertex` (the emulated vertex id of WebGL1) is not member data: the render item fills it with serial ids
    if (k === 'aVertex') continue;
    if (spec.type === 'attribute' && spec.divisor === 0) {
      // the members' arrays as they are on the CPU: encoded normals three floats a vertex (`oct-normals.ts`)
      // the arrays by the kind: integers as integers (`aGroup`)
      const ctor = spec.kind === 'uint32' ? Uint32Array : spec.kind === 'int32' ? Int32Array : Float32Array;
      ret.push({ key: k, itemSize: spec.kind === 'oct16' ? OctNormalItemSize : spec.itemSize, ctor });
    }
  }
  return ret;
}

type MergedTypeDescriptor = {
  readonly drawMode: DrawMode;
  readonly shaderCode: ShaderCode;
  readonly schema: RenderableSchema;
  readonly hasElements: boolean;
  /** texel count of 'item'-granularity textures: the impostors' data, from their items drawn (`drawCount`) */
  itemTexels: (v: MergeRecord) => number;
  /** kind-specific textures to merge */
  readonly extraTextures: MergedTexSpec[];
  readonly vertexAttributes: VertexAttribute[];
  /**
   * a segment drawn from its first vertex 0 (`segments.drawBases` 0): its vertices fetched by a vertex index of its own
   * (surfaces in the vertex arena, through their page tables), not taken from merged vertex buffers
   */
  readonly localVertexIndex?: boolean;
};

/**
 * Spheres from which `gpuCulling: 'auto'` culls on the GPU where the device has the sphere raster, which takes merged
 * objects culled there only: faster at 300k spheres and up on both GPUs measured (3J3Q 1.48 -> 0.63 ms, 61.9 -> 11.5 ms on
 * an integrated GPU), about 0.1 ms slower at a few hundred. Such an object is merged for
 * it (merged spheres at any count, `resolveMergedCulling`), the renderer culling it on the GPU only where the raster
 * takes it (`'auto'` from this count) (`Renderable.rasterSpheres`,
 * `sphereRasterObjects`), else on the CPU
 */
export const AutoGpuCullingMinRasterSpheres = 100_000;

/** Whether merged objects can be culled on the GPU (`gpuCulling`): compute and indirect draws by first instance */
export function canCullOnGpu(ctx: GraphicsContext | undefined) {
  const compute = ctx?.compute;
  return (
    !!compute &&
    !!ctx.capabilities.indirectInstanceRanges &&
    // the instance copy binds 8 storage buffers, all the core limits allow
    compute.isKernelSupported(CellCullKernel, CellCullSchema) &&
    compute.isKernelSupported(InstanceCopyKernel, InstanceCopySchema) &&
    compute.isKernelSupported(CullArgsKernel, CullArgsSchema)
  );
}

export const MergedTypeDescriptors: { [k in MergedType]: MergedTypeDescriptor } = {
  spheres: {
    drawMode: 'triangles',
    shaderCode: SpheresShaderCode,
    schema: SpheresSchema,
    hasElements: false,
    // one position texel per sphere, drawn as 6 indices; quantized centers (`dSites`) their sites', the other the first
    // member's placeholder (`none`)
    itemTexels: (v) => v.drawCount.ref.value / 6,
    extraTextures: [
      { tex: 'tPositionGroup', itemSize: 4, float: true, granularity: (v) => (hasSites(v) ? 'none' : 'item') },
      { tex: 'tSite', itemSize: 4, int16: true, granularity: (v) => (hasSites(v) ? 'item' : 'none') },
      ...SiteColorTexSpecs,
    ],
    vertexAttributes: getVertexAttributes(SpheresSchema),
  },
  mesh: {
    drawMode: 'triangles',
    shaderCode: MeshShaderCode,
    schema: MeshSchema,
    hasElements: true,
    itemTexels: () => 0,
    extraTextures: SiteColorTexSpecs,
    vertexAttributes: getVertexAttributes(MeshSchema),
  },
  cylinders: {
    drawMode: 'triangles',
    shaderCode: CylindersShaderCode,
    schema: CylindersSchema,
    hasElements: false,
    // drawn as 6 indices, three data texels each, or one of the two sites they are between and the sites by group
    itemTexels: (v) => v.drawCount.ref.value / 6,
    extraTextures: [
      {
        tex: 'tCylinder',
        itemSize: 4,
        float: true,
        granularity: (v) => (hasCylinderSites(v) ? 'none' : 'item'),
        factor: () => 3,
      },
      { tex: 'tCylinderSites', itemSize: 4, int16: true, granularity: (v) => (hasCylinderSites(v) ? 'item' : 'none') },
      { tex: 'tSite', itemSize: 4, int16: true, granularity: (v) => (hasCylinderSites(v) ? 'group' : 'none') },
      ...SiteColorTexSpecs,
    ],
    vertexAttributes: getVertexAttributes(CylindersSchema),
  },
  tubes: {
    drawMode: 'triangles',
    shaderCode: TubesShaderCode,
    schema: TubesSchema,
    hasElements: false,
    // three data texels per control point, counted by its shader code's pattern
    itemTexels: (v) => (v.drawCount.ref.value / TubesShaderCode.itemIndices!.pattern.length) * 3,
    extraTextures: [{ tex: 'tTube', itemSize: 4, float: true, granularity: () => 'item' }, ...SiteColorTexSpecs],
    vertexAttributes: getVertexAttributes(TubesSchema),
  },
  lines: {
    drawMode: 'triangles',
    shaderCode: LinesShaderCode,
    schema: LinesSchema,
    hasElements: false,
    // two data texels per line, drawn as 6 indices
    itemTexels: (v) => (v.drawCount.ref.value / 6) * 2,
    extraTextures: [{ tex: 'tLine', itemSize: 4, float: true, granularity: () => 'item' }],
    vertexAttributes: getVertexAttributes(LinesSchema),
  },
  points: {
    drawMode: 'triangles',
    shaderCode: PointsShaderCode,
    schema: PointsSchema,
    hasElements: false,
    // one position texel per point, drawn as 6 indices
    itemTexels: (v) => v.drawCount.ref.value / 6,
    extraTextures: [{ tex: 'tPositionGroup', itemSize: 4, float: true, granularity: () => 'item' }],
    vertexAttributes: getVertexAttributes(PointsSchema),
  },
  // surfaces in the vertex arena (`dIsoArena`, WebGPU): of one arena, its vertices and table buffer bound once, each
  // segment's page table at its base (the segment data's, `segmentIsoTableBase`), its vertices fetched from 0
  'texture-mesh': {
    drawMode: 'triangles',
    shaderCode: MeshShaderCode,
    schema: TextureMeshSchema,
    hasElements: false,
    itemTexels: () => 0,
    extraTextures: SiteColorTexSpecs,
    vertexAttributes: getVertexAttributes(TextureMeshSchema),
    localVertexIndex: true,
  },
};

/**
 * Lines in the vertex arena (`dIsoArena`, WebGPU: an isosurface's wireframe), as its texture meshes: of one arena, each
 * segment's page table at its base, its lines drawn from vertex 0 (6 a line, unindexed), their ends fetched through
 * its table; no data of their own (`tLine` empty)
 */
const ArenaLinesDescriptor: MergedTypeDescriptor = {
  ...MergedTypeDescriptors.lines,
  itemTexels: () => 0,
  extraTextures: [],
  localVertexIndex: true,
};

/** The descriptor of a merged object of `type` whose members are like `values` (lines of the vertex arena apart) */
export function getMergedTypeDescriptor(type: MergedType, values: MergeableValues): MergedTypeDescriptor {
  return type === 'lines' && isArenaValues(values) ? ArenaLinesDescriptor : MergedTypeDescriptors[type];
}

/** Whether `values` are of a geometry in the vertex arena (`dIsoArena`) */
export function isArenaValues(values: MergeableValues | MergeRecord) {
  return !!(values as { dIsoArena?: ValueCell<boolean> }).dIsoArena?.ref.value;
}

/** The keys of the records of a merged object of `type` with the shared values `shared` (`MergeRecord`) */
export function getMergeRecordKeys(type: MergedType, shared: MergeableValues): string[] {
  const { vertexAttributes, hasElements, extraTextures } = getMergedTypeDescriptor(type, shared);
  const keys: string[] = [...MergeRecordKeys];
  for (const k of MergeRecordOptionalKeys) if (shared[k] !== undefined) keys.push(k);
  for (const { key } of vertexAttributes) keys.push(key);
  if (hasElements) keys.push('elements');
  for (const { tex } of [...extraTextures, ...BaseTexSpecs]) {
    if (shared[tex] !== undefined && !keys.includes(tex)) keys.push(tex);
  }
  return keys;
}

/** The record of `values` (of `type`, `getMergeRecordKeys`): its cells of the record's keys alone, not copied */
export function pickMergeRecord(type: MergedType, values: MergeableValues, keys = getMergeRecordKeys(type, values)) {
  const record: { [k: string]: ValueCell<any> | undefined } = {};
  for (const k of keys) record[k] = values[k];
  return record as MergeRecord;
}

//

function isDefineKey(k: string) {
  return k.length > 1 && k[0] === 'd' && k[1] >= 'A' && k[1] <= 'Z';
}

/**
 * Signature of everything that must be equal across members sharing a merged
 * render item: define values, granularity resolution, and lod configuration.
 *
 * Note: `lodLevels[j]`'s `scale` (index 3) is intentionally excluded - it is
 * data-dependent per member (see `Spheres.getLodLevelsValue`, based on that
 * member's own sphere count), not part of the user-configured lod preset
 * (only min/max are). Per-member scales are instead carried in the
 * segment data (`tSegment`, see `SegmentSchema`) and selected in the shader
 * via `uLodLevel`, so they never need to match here.
 */
export function getMergeKey(values: MergeableValues): string {
  // checked per member on every update of a merged representation: computed again only where a cell it reads changed
  let cached = mergeKeys.get(values);
  if (!cached) {
    const keys = intern(internedDefineKeys, Object.keys(values).filter(isDefineKey).sort());
    // the color type: types of one define read their layer by another granularity (`object` and `instance`)
    const cells = [...keys.map((k) => values[k]), values.uInstanceGranularity, values.colorType, values.uLod];
    // the one color of a uniform color type: an object draws one (`uColor`, compared by its components as `uLod`;
    // watched whatever the type, which may become uniform)
    const uColor = (values as unknown as { uColor?: ValueCell<Vec3> }).uColor;
    const color = uColor ? cells.push(uColor) - 1 : -1;
    if (values.lodLevels) cells.push(values.lodLevels);
    // items with levels by patterns: their finest grid, set again as a quality changes (`computeMergeKey`)
    const itemLevel = (values as { itemLevel?: ValueCell<number> }).itemLevel;
    if (itemLevel) cells.push(itemLevel);
    const { uDoubleSided } = values as { uDoubleSided?: ValueCell<boolean> };
    if (uDoubleSided) cells.push(uDoubleSided);
    // a surface in the vertex arena: its arena (`getArenaKey`) read again where its vertices' buffer changed (grown, or
    // the surface moved)
    const isoVertices = (values as { sIsoVertices?: ValueCell<unknown> }).sIsoVertices;
    if (isoVertices) cells.push(isoVertices);
    // the index of `uLod` (compared by its components), not looked up per cell: values have too many keys for fast reads
    const lod = keys.length + 2;
    cached = { keys, cells, lod, color, versions: cells.map(() => -1), seen: cells.map(() => undefined), key: '' };
    mergeKeys.set(values, cached);
  }
  // updates bump versions of cells whose values stay (`ValueCell.update` of the same define): compared by value
  const { cells, versions, seen, lod, color } = cached;
  let changed = false;
  for (let i = 0, il = cells.length; i < il; ++i) {
    const cell = cells[i];
    if (cell.ref.version === versions[i]) continue;
    versions[i] = cell.ref.version;
    const value = cell.ref.value;
    if (i === lod) {
      const last = seen[i] as Vec4 | undefined;
      if (!last || !Vec4.exactEquals(last, value as Vec4)) {
        seen[i] = Vec4.clone(value as Vec4);
        changed = true;
      }
    } else if (i === color) {
      const last = seen[i] as Vec3 | undefined;
      if (!last || !Vec3.exactEquals(last, value as Vec3)) {
        seen[i] = Vec3.clone(value as Vec3);
        changed = true;
      }
    } else if (value !== seen[i]) {
      seen[i] = value;
      changed = true;
    }
  }
  if (changed) cached.key = intern(internedMergeKeys, computeMergeKey(values, cached.keys));
  return cached.key;
}

/**
 * Whether `values` has the merge key of `shared` (`getMergeKey`), compared cell by cell, not as a string: a member's
 * part found without its key (a new member's values are new, its key computed in full: the NPC's 94 k members, about
 * 1 s and 1 GB of strings). The same rules as `computeMergeKey`: the same define keys and values, instance granularity,
 * color type, `uLod` by its components, level ranges and the arena drawn from
 */
export function sharesMergeKey(values: MergeableValues, shared: MergeableValues, inherited = false): boolean {
  // its define keys counted below by `for...in`, which also lists inherited ones: values whose prototype's cells are
  // theirs (`inherited`: a merged member's over its visual's template) by them, others with a prototype (a record, its
  // shared values its prototype) by the keys' strings
  if (!inherited && Object.getPrototypeOf(values) !== Object.prototype) {
    return getMergeKey(values) === getMergeKey(shared);
  }
  getMergeKey(shared);
  const { keys, seen, lod } = mergeKeys.get(shared)!;
  const v = values as unknown as { [k: string]: ValueCell<unknown> | undefined };
  // the same define keys: those of `shared` with their values, and no other
  for (let i = 0, il = keys.length; i < il; ++i) {
    const cell = v[keys[i]];
    if (!cell || cell.ref.value !== seen[i]) return false;
  }
  if (countDefineKeys(values, inherited) !== keys.length) return false;
  if (values.uInstanceGranularity.ref.value !== seen[keys.length]) return false;
  if (values.colorType.ref.value !== seen[keys.length + 1]) return false;
  const uColor = getUniformColor(values);
  const sharedColor = getUniformColor(shared);
  if (uColor && sharedColor && !Vec3.exactEquals(uColor.ref.value, sharedColor.ref.value)) return false;
  if (!Vec4.exactEquals(values.uLod.ref.value as Vec4, seen[lod] as Vec4)) return false;
  if (getMergeLodKey(values.lodLevels) !== getMergeLodKey(shared.lodLevels)) return false;
  if (getItemLevel(values) !== getItemLevel(shared)) return false;
  if (getDoubleSided(values) !== getDoubleSided(shared)) return false;
  const arena = (values as { dIsoArena?: ValueCell<boolean> }).dIsoArena?.ref.value;
  return !arena || getArenaKey(values) === getArenaKey(shared);
}

/**
 * The define keys of `values`, with its prototype's where `inherited` (one level: a member's values over its visual's
 * template): the template's counted once (`templateDefineKeys`), the member's own by its own keys. A `for...in` over
 * them was 6.5 µs a member against 0.2 µs over plain values (no cached key list with a prototype of properties)
 */
function countDefineKeys(values: object, inherited: boolean) {
  let count = 0;
  if (!inherited) {
    for (const k in values) if (isDefineKey(k)) ++count;
    return count;
  }
  const proto = Object.getPrototypeOf(values) as object;
  let inProto = templateDefineKeys.get(proto);
  if (!inProto) {
    inProto = new Set(Object.keys(proto).filter(isDefineKey));
    templateDefineKeys.set(proto, inProto);
  }
  count = inProto.size;
  for (const k of Object.keys(values)) if (isDefineKey(k) && !inProto.has(k)) ++count;
  return count;
}

/** A template's define keys (`countDefineKeys`): its cells are replaced, never its keys */
const templateDefineKeys = new WeakMap<object, Set<string>>();

/**
 * Equal merge keys as one string and equal define key lists as one array: kept per member (100k members, several
 * hundred characters each). Strings compare by value, so interning changes no result; cleared when large, the kept
 * ones then stay distinct copies
 */
const internedMergeKeys = new Map<string, string>();
const internedDefineKeys = new Map<string, string[]>();

function intern<T extends string | string[]>(table: Map<string, T>, value: T): T {
  const key = typeof value === 'string' ? value : value.join();
  const interned = table.get(key);
  if (interned !== undefined) return interned;
  if (table.size >= 1024) table.clear();
  table.set(key, value);
  return value;
}

/** `getMergeKey` per values, with the define keys and the cells it reads and their versions when it was computed */
const mergeKeys = new WeakMap<
  MergeableValues,
  {
    keys: string[];
    cells: ValueCell<unknown>[];
    lod: number;
    /** the index of `uColor`, -1 without one */
    color: number;
    versions: number[];
    seen: unknown[];
    key: string;
  }
>();

/** The one color values of a uniform color type are drawn in (`uColor`), none of another type */
function getUniformColor(values: MergeableValues) {
  if (values.colorType.ref.value !== 'uniform') return undefined;
  return (values as unknown as { uColor?: ValueCell<Vec3> }).uColor;
}

function computeMergeKey(values: MergeableValues, defineKeys: readonly string[]) {
  const parts: string[] = [];
  for (const k of defineKeys) {
    parts.push(`${k}:${values[k].ref.value}`);
  }
  parts.push(`ig:${values.uInstanceGranularity.ref.value}`);
  parts.push(`ct:${values.colorType.ref.value}`);
  const uColor = getUniformColor(values);
  if (uColor) parts.push(`uColor:${(uColor.ref.value as Vec3).join(',')}`);
  parts.push(`uLod:${(values.uLod.ref.value as Vec4).join(',')}`);
  // items with levels by patterns (`ItemLevelsSchema`): an object is drawn from one finest grid on
  const itemLevel = getItemLevel(values);
  if (itemLevel !== undefined) parts.push(`il:${itemLevel}`);
  const doubleSided = getDoubleSided(values);
  if (doubleSided !== undefined) parts.push(`ds:${doubleSided}`);
  parts.push(getMergeLodKey(values.lodLevels));
  if ((values as { dIsoArena?: ValueCell<boolean> }).dIsoArena?.ref.value) parts.push(`arena:${getArenaKey(values)}`);
  return parts.join('|');
}

/** The finest grid items with levels by patterns are drawn from (`ItemLevelsSchema.itemLevel`), none without */
export function getItemLevel(values: MergeableValues | object): number | undefined {
  return (values as { itemLevel?: ValueCell<number> }).itemLevel?.ref.value;
}

/**
 * Whether both sides are drawn (`uDoubleSided`), none of a type without: part of the merge key. Why: an object is drawn
 * by one value, and it is by a member's quality (`getQualityProps`), so members of two qualities may be of two
 */
export function getDoubleSided(values: MergeableValues | object): boolean | undefined {
  return (values as { uDoubleSided?: ValueCell<boolean> }).uDoubleSided?.ref.value;
}

/**
 * `getMergeKey` without the finest grid of items with levels by patterns and the sides drawn: what a merged object's
 * layout is of. Why: a grid is an index pattern over the same vertex ids and the sides a draw's state, so members that
 * change one together keep their data where it is
 */
export function getLayoutMergeKey(values: MergeableValues): string {
  const itemLevel = getItemLevel(values);
  const doubleSided = getDoubleSided(values);
  let key = getMergeKey(values);
  if (itemLevel !== undefined) key = key.replace(`|il:${itemLevel}|`, '|');
  if (doubleSided !== undefined) key = key.replace(`|ds:${doubleSided}|`, '|');
  return key;
}

const arenaKeys = new WeakMap<object, number>();
let nextArenaKey = 0;
/**
 * The vertex arena of a surface drawn from one (its geometry's `ArenaSurface`, held by `meta` as `arena`: read by its
 * shape, `gl/` does not import the geometry layer), as a number: members of one arena merge (one buffer bound)
 */
/** The vertex arena of `values`' geometry, as a number (-1: not in one): surfaces of one arena merge (`getMergeKey`) */
export function getMergeArena(values: MergeableValues | MergeRecord) {
  return getArenaKey(values);
}

export function getArenaKey(values: MergeableValues | MergeRecord) {
  const meta = (values as { meta?: ValueCell<unknown> }).meta?.ref.value as { arena?: { vertexArena?: object } };
  const arena = meta?.arena?.vertexArena;
  if (!arena) return -1;
  let key = arenaKeys.get(arena);
  if (key === undefined) arenaKeys.set(arena, (key = nextArenaKey++));
  return key;
}

/**
 * A member's levels `value` as levels of the ranges of `to` (an object's, ranges of its members' indices,
 * `LodLevelsValue.ranges`): `value` where its ranges are those; else per range the level of `value` drawn where the
 * range starts, all of the member's draw where it has none. A merged object is of one set of ranges (`getMergeLodKey`),
 * but its members' levels are written one by one with their geometries (a list's targets made over frames), the
 * members grouped again only after: a member of other levels is drawn by the object's until then, not left out
 */
export function conformLodLevels(value: LodLevelsValue | undefined, to: LodLevelsValue): LodLevelsValue {
  // each member's own starts (`LodLevelsValue.own`): its own, of as many levels
  if (value?.ranges && value.own && to.own && value.length === to.length) return value;
  if (value?.ranges && value.length === to.length) {
    let same = true;
    for (let j = 0; j < to.length && same; ++j) same = value[j][0] === to[j][0] && value[j][1] === to[j][1];
    if (same) return value;
  }
  const levels = to.map((r): LodLevelsValue[0] => {
    const own = value?.ranges ? value.find((l) => l[0] <= r[0] && r[0] < l[1]) : undefined;
    return own ? [r[0], r[1], own[2], own[3], own[4], own[5], own[6], own[7]] : [r[0], r[1], LodWholeCount, 1, 1, 0];
  });
  return Object.assign(levels, {
    pixelSize: to.pixelSize,
    ranges: true,
    fade: to.fade,
    fadeMode: to.fadeMode,
    fadeBy: to.fadeBy,
  }) as LodLevelsValue;
}

const SupportedSizeTypes = ['uniform', 'object', 'instance', 'group', 'groupInstance', 'vertex', 'siteType'];
/** the color types: the size types' and per vertex and instance (`SegmentTexels`' offset, the shaders' index) */
const SupportedColorTypes = [...SupportedSizeTypes, 'vertexInstance'];
const SupportedIgTypes = ['instance', 'groupInstance'];
/** the layers that may be per vertex and instance (smoothed: overpaint, transparency, emissive, substance) */
const SupportedVertexLayerTypes = [...SupportedIgTypes, 'vertexInstance'];

/**
 * Whether `members` merge into one object of `type`; `layers` false: their layers' types not checked (values whose
 * layers the merged object sets again its own way, e.g. per-group visuals' smoothed layers, `UnitsRepresentation`)
 */
export function canMergeValues(
  type: string,
  members: readonly MergeableValues[],
  layers = true,
  /** colors smoothed into a grid merge too: a per-group mesh's, which a merged visual smooths per vertex instead */
  gridColors = false,
): boolean {
  if (!isMergeableType(type)) return false;
  // a single member merges as well (culled on the GPU): how many is the caller's (`canMergeRenderObjects`)
  if (members.length < 1) return false;

  // a palette the theme's (its texture, domain and default shared values), looked up after `tColor`, read by segment
  const first = members[0];
  // surfaces in the vertex arena merge as texture meshes, their wireframes as lines (of one arena: the merge key);
  // texture meshes only so (WebGL's in textures don't)
  const arena = isArenaValues(first);
  if (arena ? type !== 'texture-mesh' && type !== 'lines' : type === 'texture-mesh') return false;
  const colorType = first.colorType.ref.value;
  const smoothed = gridColors && (colorType === 'volume' || colorType === 'volumeInstance');
  if (!smoothed && !SupportedColorTypes.includes(colorType)) return false;
  if (first.sizeType && !SupportedSizeTypes.includes(first.sizeType.ref.value)) return false;
  if (layers && !canMergeLayers(first)) return false;

  const key = getMergeKey(first);
  for (let i = 1, il = members.length; i < il; ++i) {
    if (getMergeKey(members[i]) !== key) return false;
  }
  return true;
}

function canMergeLayers(first: MergeableValues) {
  if (first.dOverpaint.ref.value && !SupportedVertexLayerTypes.includes(first.overpaintType.ref.value)) return false;
  if (first.dTransparency.ref.value && !SupportedVertexLayerTypes.includes(first.transparencyType.ref.value)) {
    return false;
  }
  if (first.dEmissive.ref.value && !SupportedVertexLayerTypes.includes(first.emissiveType.ref.value)) return false;
  if (first.dSubstance.ref.value && !SupportedVertexLayerTypes.includes(first.substanceType.ref.value)) return false;
  if (first.dClipping.ref.value && !SupportedIgTypes.includes(first.clippingType.ref.value)) return false;
  if (first.dWiggle.ref.value && !SupportedIgTypes.includes(first.wiggleType.ref.value)) return false;
  return true;
}
