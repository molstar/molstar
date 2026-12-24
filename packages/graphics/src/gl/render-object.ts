/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { RenderableState, Renderable } from './renderable.js';
import { idFactory } from '@molstar/core/util/id-factory';
import { UserTiming } from '@molstar/core/task/util/user-timing';
import type { GraphicsContext } from './context.js';
import {
  type DirectVolumeValues,
  DirectVolumeRenderable,
  DirectVolumeRenderableSchema,
} from './renderable/direct-volume.js';
import { type MeshValues, MeshRenderable, MeshRenderableSchema } from './renderable/mesh.js';
import { type PointsValues, PointsRenderable, PointsRenderableSchema } from './renderable/points.js';
import {
  type GaussianSplatsValues,
  GaussianSplatsRenderable,
  GaussianSplatsRenderableSchema,
} from './renderable/gaussian-splats.js';
import { releaseForeignSplatOrder } from './renderable/gaussian-splats-order.js';
import { type LinesValues, LinesRenderable, LinesRenderableSchema } from './renderable/lines.js';
import { type SpheresValues, SpheresRenderable, SpheresRenderableSchema } from './renderable/spheres.js';
import { type TextValues, TextRenderable, TextRenderableSchema } from './renderable/text.js';
import {
  type TextureMeshValues,
  TextureMeshRenderable,
  TextureMeshRenderableSchema,
} from './renderable/texture-mesh.js';
import { type ImageValues, ImageRenderable, ImageRenderableSchema } from './renderable/image.js';
import { CylindersRenderable, CylindersRenderableSchema, type CylindersValues } from './renderable/cylinders.js';
import { TubesRenderable, TubesRenderableSchema, type TubesValues } from './renderable/tubes.js';
import type { Transparency } from './render-item.js';
import type { GlobalDefines, RenderableSchema } from './renderable/schema.js';
import {
  CylindersShaderCode,
  TubesShaderCode,
  DirectVolumeShaderCode,
  GaussianSplatsShaderCode,
  ImageShaderCode,
  LinesShaderCode,
  MeshShaderCode,
  PointsShaderCode,
  type ShaderCode,
  SpheresShaderCode,
  TextShaderCode,
} from './shader-code.js';
import { assertUnreachable } from '@molstar/core/util/type-helpers';
import { isNullTexture, type Texture, transferTexture } from './texture.js';
import type { StorageBuffer } from './compute.js';
import { ValueCell } from '@molstar/core/util/value-cell';
import { applyPendingGrid, type InstanceGridValues } from './transform-parts.js';
import {
  canCullOnGpu,
  canMergeValues,
  createMergedValues,
  isMergeableType,
  type Merged,
  type MergeableValues,
  type MergeRecord,
  type MergedInstanceSource,
  MergedRenderable,
  type MergedType,
  getMergedRenderableSchema,
  getMergedShaderCode,
} from './renderable/merged.js';
import type { MergedWants } from './renderable/merged-wants.js';

const getNextId = idFactory(0, 0x7fffffff);

export const getNextMaterialId = idFactory(0, 0x7fffffff);

export interface GraphicsRenderObject<T extends RenderObjectType = RenderObjectType> {
  readonly id: number;
  readonly type: T;
  readonly values: RenderObjectValues<T>;
  readonly state: RenderableState;
  readonly materialId: number;
}

export type RenderObjectType =
  | 'mesh'
  | 'points'
  | 'spheres'
  | 'cylinders'
  | 'tubes'
  | 'text'
  | 'lines'
  | 'direct-volume'
  | 'image'
  | 'texture-mesh'
  | 'gaussian-splats';

export type RenderObjectValues<T extends RenderObjectType> = T extends 'mesh'
  ? MeshValues
  : T extends 'points'
    ? PointsValues
    : T extends 'spheres'
      ? SpheresValues
      : T extends 'cylinders'
        ? CylindersValues
        : T extends 'tubes'
          ? TubesValues
          : T extends 'text'
            ? TextValues
            : T extends 'lines'
              ? LinesValues
              : T extends 'direct-volume'
                ? DirectVolumeValues
                : T extends 'image'
                  ? ImageValues
                  : T extends 'texture-mesh'
                    ? TextureMeshValues
                    : T extends 'gaussian-splats'
                      ? GaussianSplatsValues
                      : never;

//

export function createRenderObject<T extends RenderObjectType>(
  type: T,
  values: RenderObjectValues<T>,
  state: RenderableState,
  materialId: number,
): GraphicsRenderObject<T> {
  return { id: getNextId(), type, values, state, materialId } as GraphicsRenderObject<T>;
}

//

/**
 * A render object that draws the values of many members with one render item, to reduce draw calls: its members'
 * records (`Merged.records`, `MergeRecord`) and the values they share, one form whoever made it (member render objects,
 * `createMergedRenderObject`; records, `createMergedRecordsRenderObject`). Its members, one by one: `getMergedMembers`
 */
export interface MergedGraphicsRenderObject<T extends RenderObjectType = RenderObjectType>
  extends GraphicsRenderObject<T> {
  readonly merged: Merged;
  /** the values its records share (of its type and merge key: its defines, uniforms, props and clip) */
  readonly shared: RenderObjectValues<T>;
}

export function isMergedRenderObject<T extends RenderObjectType>(
  o: GraphicsRenderObject<T>,
): o is MergedGraphicsRenderObject<T> {
  return 'merged' in o;
}

const mergedMemberViews = new WeakMap<
  MergedGraphicsRenderObject,
  { readonly records: readonly MergeRecord[]; readonly members: readonly GraphicsRenderObject[] }
>();

/**
 * The members of `o` to read one by one (geometry export, debug helpers, benchmarks), in its records' order: a view of
 * each record (its cells over the shared values, its state and material the object's; the same views while its records
 * are); where its instances are kept elsewhere (`MergedInstanceSource`: its records hold none) those it writes out
 * (`getMembers`), as many as there are: not for what runs a frame
 */
export function getMergedMembers<T extends RenderObjectType>(
  o: MergedGraphicsRenderObject<T>,
): ReadonlyArray<GraphicsRenderObject<T>> {
  if (o.merged.source) return (o.merged.source.getMembers?.() ?? []) as readonly GraphicsRenderObject<T>[];
  const { records } = o.merged;
  const cached = mergedMemberViews.get(o);
  if (cached?.records === records) return cached.members as GraphicsRenderObject<T>[];
  const { shared } = o;
  const members = records.map(
    (r): GraphicsRenderObject<T> => ({
      id: o.id,
      type: o.type,
      values: Object.setPrototypeOf({ ...r }, shared) as RenderObjectValues<T>,
      state: o.state,
      materialId: o.materialId,
    }),
  );
  mergedMemberViews.set(o, { records, members });
  return members;
}

/**
 * The members of `o` (`getMergedMembers`) with the finest geometry made of each, where its levels' geometries are not
 * its own (`MergedWants.finestValues`): as they are now, read anew each time (geometry export)
 */
export function getFinestMergedMembers<T extends RenderObjectType>(
  o: MergedGraphicsRenderObject<T>,
): ReadonlyArray<GraphicsRenderObject<T>> {
  const members = getMergedMembers(o);
  const { wants } = o.merged;
  if (!wants?.finestValues) return members;
  return members.map((m, i) => {
    const finest = wants.finestValues!(i);
    return finest ? { ...m, values: Object.assign(Object.create(m.values), finest) as RenderObjectValues<T> } : m;
  });
}

/** `minCount`: 1 for a merged object of one member (culled on the GPU, `mergeRenderObjectsByType`) */
export function canMergeRenderObjects(members: readonly GraphicsRenderObject[], minCount = 2): boolean {
  if (members.length < minCount) return false;
  const { type, materialId } = members[0];
  if (!isMergeableType(type)) return false;
  for (const m of members) {
    if (m.type !== type) return false;
    if (m.materialId !== materialId) return false;
  }
  if (
    !canMergeValues(
      type,
      members.map((m) => m.values as MergeableValues),
    )
  )
    return false;
  return true;
}

/**
 * A merged render object of member render objects, assuming `canMergeRenderObjects(members)`: their values its records
 * (their cells, no copies), the first's its shared values; the first member's state its state. The members are not
 * added to a scene themselves
 */
export function createMergedRenderObject<T extends RenderObjectType>(
  members: readonly GraphicsRenderObject<T>[],
  /**
   * `rasterOnly`: culled on the GPU for the sphere raster only (`Renderable.rasterSpheres`); `source`: the instances
   * kept elsewhere (`MergedInstanceSource`)
   */
  options?: {
    readonly gpuCulling?: boolean;
    readonly rasterOnly?: boolean;
    readonly source?: MergedInstanceSource;
    /** the members whose finer levels of detail are made as a view wants them (`MergedWants`) */
    readonly wants?: MergedWants;
  },
): MergedGraphicsRenderObject<T> {
  if (!isMergeableType(members[0].type)) throw new Error(`unsupported merged render object type '${members[0].type}'`);
  // the members' values their records (a record view: their cells, no copies), the first's the shared values
  const merged = createMergedValues(
    members[0].type,
    members[0].values as MergeableValues,
    members.map((m) => m.values as MergeableValues),
    options?.gpuCulling,
    options?.rasterOnly,
    options?.source,
    undefined,
    options?.wants,
  );
  return {
    id: getNextId(),
    type: members[0].type,
    values: merged.values as unknown as RenderObjectValues<T>,
    state: members[0].state,
    materialId: members[0].materialId,
    merged,
    shared: members[0].values,
  };
}

/**
 * A merged render object of `records` (`MergeRecord`) and the values they share `shared` (of `type`, their merge key:
 * the object's defines, uniforms, props and clip), its state its own
 */
export function createMergedRecordsRenderObject<T extends RenderObjectType>(
  type: T,
  shared: RenderObjectValues<T>,
  records: readonly MergeRecord[],
  state: RenderableState,
  materialId: number,
  options?: {
    readonly gpuCulling?: boolean;
    readonly rasterOnly?: boolean;
    readonly source?: MergedInstanceSource;
    /** advanced by the records' owner where it writes their cells but observed ones (`Merged.recordsUnchanged`) */
    readonly recordsVersion?: ValueCell<number>;
    /** the records whose finer levels of detail are made as a view wants them (`MergedWants`) */
    readonly wants?: MergedWants;
  },
): MergedGraphicsRenderObject<T> {
  if (!isMergeableType(type)) throw new Error(`unsupported merged render object type '${type}'`);
  const merged = createMergedValues(
    type,
    shared as unknown as MergeableValues,
    records,
    options?.gpuCulling,
    options?.rasterOnly,
    options?.source,
    options?.recordsVersion,
    options?.wants,
  );
  return {
    id: getNextId(),
    type,
    values: merged.values as unknown as RenderObjectValues<T>,
    state,
    materialId,
    merged,
    shared,
  };
}

function isTexture(x: unknown): x is Texture {
  return (
    typeof x === 'object' &&
    x !== null &&
    typeof (x as Texture).define === 'function' &&
    typeof (x as Texture).getWidth === 'function'
  );
}

function isStorageBuffer(x: unknown): x is StorageBuffer {
  return (
    typeof x === 'object' &&
    x !== null &&
    typeof (x as StorageBuffer).copyTo === 'function' &&
    typeof (x as StorageBuffer).readAsync === 'function'
  );
}

/** The storage buffer of a value: a buffer, or the buffer of draw arguments (`DrawIndirect`) */
function getStorageBuffer(v: unknown): StorageBuffer | undefined {
  if (isStorageBuffer(v)) return v;
  if (typeof v === 'object' && v !== null && 'buffer' in v && isStorageBuffer(v.buffer)) return v.buffer;
}

/** Calls `f` with the value cells of `o` and of its members */
function forEachCell(o: GraphicsRenderObject, f: (cell: ValueCell<unknown>) => void) {
  const add = (values: object) => {
    // own keys: a record's prototype may be its object's shared values (`UnitsMergedVisual`), walked once as `o.values`
    for (const k of Object.keys(values)) {
      const cell = (values as Record<string, ValueCell<unknown> | undefined>)[k];
      // a lazy value (a getter: a page store's `aSegment`, its every instance's, gigabytes for a template's copies) not
      // read: computed on the CPU where drawn so, never a texture or a buffer
      if (cell?.ref && !Object.getOwnPropertyDescriptor(cell.ref, 'value')?.get) f(cell);
    }
  };
  if (isMergedRenderObject(o)) for (const r of o.merged.records) add(r);
  add(o.values);
}

/** The value cells of `o` (and of its members) holding textures not owned by `graphics` */
function getForeignTextureCells(o: GraphicsRenderObject, graphics: GraphicsContext): ValueCell<Texture>[] {
  const cells: ValueCell<Texture>[] = [];
  forEachCell(o, (cell) => {
    const v = cell.ref.value;
    if (isTexture(v) && !isNullTexture(v) && !graphics.resources.ownsTexture(v)) {
      if (!cells.includes(cell as ValueCell<Texture>)) cells.push(cell as ValueCell<Texture>);
    }
  });
  return cells;
}

/**
 * Whether values of `o` hold storage buffers not created by the compute context of `graphics` (e.g. GPU surfaces in the
 * vertex arena of the previous context); computed, never transferred
 */
function hasForeignBuffers(o: GraphicsRenderObject, graphics: GraphicsContext): boolean {
  let foreign = false;
  forEachCell(o, (cell) => {
    const buffer = getStorageBuffer(cell.ref.value);
    if (buffer && !graphics.compute?.ownsBuffer(buffer)) foreign = true;
    // a data array written on the GPU (`DataArray.gpu`) by another context's kernels
    const gpu = (cell.ref.value as { gpu?: { compute: unknown } } | undefined)?.gpu;
    if (gpu && gpu.compute !== graphics.compute) foreign = true;
  });
  return foreign;
}

/**
 * Whether values of `o` hold textures or storage buffers of another graphics context than `graphics`. Checked by every
 * visual update: a render object found without any is remembered for its context (values set later come from the
 * context their producers draw with), checked again for another one (a restore, a backend switch)
 */
export function hasForeignResources(o: GraphicsRenderObject, graphics: GraphicsContext): boolean {
  if (checkedContexts.get(o) === graphics) return false;
  const foreign = getForeignTextureCells(o, graphics).length > 0 || hasForeignBuffers(o, graphics);
  if (!foreign) checkedContexts.set(o, graphics);
  return foreign;
}
/** The context each render object was found without foreign resources for (`hasForeignResources`) */
const checkedContexts = new WeakMap<GraphicsRenderObject, GraphicsContext>();

/**
 * `hasForeignResources` for the render objects of one visual, remembered while clean: a visual creates its resources
 * with the context it is given, and a restore or a backend switch gives a new `GraphicsContext` (`setGraphics`; the
 * previous one is destroyed and never given again). So a render object found clean for a context stays clean until the
 * render object or the context changes. A foreign result is not remembered: the visual creates the geometry again and
 * the next check walks the values again. The walk (every value cell, and every merged member) on each update was about
 * a fifth of an MVS animation frame.
 */
export function createForeignResourcesCheck() {
  let cleanObject: GraphicsRenderObject | undefined;
  let cleanGraphics: GraphicsContext | undefined;
  return (o: GraphicsRenderObject, graphics: GraphicsContext): boolean => {
    if (o === cleanObject && graphics === cleanGraphics) return false;
    const foreign = hasForeignResources(o, graphics);
    cleanObject = foreign ? undefined : o;
    cleanGraphics = foreign ? undefined : graphics;
    return foreign;
  };
}

/**
 * Replaces textures of another context in the values of `o` by textures of `graphics` with the same contents, where
 * they were loaded from data (see `transferTexture`); false if some were rendered or computed (e.g. GPU surfaces), or
 * storage buffers are of another context, which their producers create again
 */
export function transferTextures(o: GraphicsRenderObject, graphics: GraphicsContext): boolean {
  // a page store's object drawn by the GPU's cull alone (its instances the culler's): none on `graphics`, its visual
  // makes what it draws there
  if (isMergedRenderObject(o) && o.merged.source?.paged && !canCullOnGpu(graphics)) return false;
  // the gaussian splats' order on the GPU: the renderer's, sorted again on `graphics`, not the object's own data
  if (o.type === 'gaussian-splats') releaseForeignSplatOrder(o.values as GaussianSplatsValues, graphics.compute);
  let complete = !hasForeignBuffers(o, graphics);
  for (const cell of getForeignTextureCells(o, graphics)) {
    // a volume's 2d grid (WebGL1) on a context with 3d textures: its visual makes the 3d grid they draw, not the 2d one
    // (WebGPU has no 2d grids, on WebGL2 they cost more memory)
    if (
      o.type === 'direct-volume' &&
      cell === (o.values as DirectVolumeValues).tGridTex &&
      graphics.capabilities.texture3d &&
      cell.ref.value.getDepth() === 0
    ) {
      complete = false;
      continue;
    }
    const texture = transferTexture(cell.ref.value, graphics);
    if (texture) ValueCell.update(cell, texture);
    else complete = false;
  }
  return complete;
}

/** What the programs of a renderable are made of: the kind of its render object, and whether it is merged */
export interface RenderableKind {
  readonly type: RenderObjectType;
  /** a merged render object (`SegmentSchema` added) */
  readonly merged: boolean;
}

const RenderablePrograms: { [T in RenderObjectType]: { shaderCode: ShaderCode; schema: RenderableSchema } } = {
  mesh: { shaderCode: MeshShaderCode, schema: MeshRenderableSchema },
  points: { shaderCode: PointsShaderCode, schema: PointsRenderableSchema },
  spheres: { shaderCode: SpheresShaderCode, schema: SpheresRenderableSchema },
  cylinders: { shaderCode: CylindersShaderCode, schema: CylindersRenderableSchema },
  tubes: { shaderCode: TubesShaderCode, schema: TubesRenderableSchema },
  text: { shaderCode: TextShaderCode, schema: TextRenderableSchema },
  lines: { shaderCode: LinesShaderCode, schema: LinesRenderableSchema },
  'direct-volume': { shaderCode: DirectVolumeShaderCode, schema: DirectVolumeRenderableSchema },
  image: { shaderCode: ImageShaderCode, schema: ImageRenderableSchema },
  'texture-mesh': { shaderCode: MeshShaderCode, schema: TextureMeshRenderableSchema },
  'gaussian-splats': { shaderCode: GaussianSplatsShaderCode, schema: GaussianSplatsRenderableSchema },
};

/** Whether `ctx` has the program of `o`'s kind (tubes are WGSL's alone): an object of a kind without is not drawn */
export function isRenderObjectSupported(ctx: GraphicsContext, o: GraphicsRenderObject) {
  const type = isMergedRenderObject(o) ? (o.merged.type as RenderObjectType) : o.type;
  return ctx.isProgramSupported(RenderablePrograms[type].shaderCode);
}

/**
 * The shader code and schema the renderables of `kind` create their programs from (the same objects), `undefined`
 * for a kind that can't be merged
 */
export function getRenderableProgramSource(kind: RenderableKind) {
  if (!kind.merged) return RenderablePrograms[kind.type];
  if (!isMergeableType(kind.type)) return;
  const type = kind.type as MergedType;
  return { shaderCode: getMergedShaderCode(type), schema: getMergedRenderableSchema(type) };
}

const RenderableKinds = new WeakMap<Renderable<any>, RenderableKind>();

/** The kind `renderable` was created as, see `createRenderable` */
export function getRenderableKind(renderable: Renderable<any>): RenderableKind | undefined {
  return RenderableKinds.get(renderable);
}

export function createRenderable<T extends RenderObjectType>(
  ctx: GraphicsContext,
  o: GraphicsRenderObject<T>,
  transparency: Transparency,
  globals: GlobalDefines,
): Renderable<any> {
  // a pending grid (`InstanceGrid.pending`) built and applied where nothing draws the instances by index: an object not
  // merged (a merged object culled on the GPU builds its members' where a CPU cull needs them)
  if (!isMergedRenderObject(o) && (o.values as { instanceGrid?: unknown }).instanceGrid) {
    applyPendingGrid(o.values as unknown as InstanceGridValues);
  }
  const renderable = _createRenderable(ctx, o, transparency, globals);
  RenderableKinds.set(renderable, {
    type: isMergedRenderObject(o) ? o.merged.type : o.type,
    merged: isMergedRenderObject(o),
  });
  return renderable;
}

function _createRenderable<T extends RenderObjectType>(
  ctx: GraphicsContext,
  o: GraphicsRenderObject<T>,
  transparency: Transparency,
  globals: GlobalDefines,
): Renderable<any> {
  if (isMergedRenderObject(o)) {
    const { merged } = o;
    return UserTiming.span('renderable: merged', () =>
      MergedRenderable(ctx, o.id, merged, o.state, o.materialId, transparency, globals),
    );
  }
  switch (o.type) {
    case 'mesh':
      return MeshRenderable(ctx, o.id, o.values as MeshValues, o.state, o.materialId, transparency, globals);
    case 'points':
      return PointsRenderable(ctx, o.id, o.values as PointsValues, o.state, o.materialId, transparency, globals);
    case 'spheres':
      return SpheresRenderable(ctx, o.id, o.values as SpheresValues, o.state, o.materialId, transparency, globals);
    case 'cylinders':
      return CylindersRenderable(ctx, o.id, o.values as CylindersValues, o.state, o.materialId, transparency, globals);
    case 'tubes':
      return TubesRenderable(ctx, o.id, o.values as TubesValues, o.state, o.materialId, transparency, globals);
    case 'text':
      return TextRenderable(ctx, o.id, o.values as TextValues, o.state, o.materialId, transparency, globals);
    case 'lines':
      return LinesRenderable(ctx, o.id, o.values as LinesValues, o.state, o.materialId, transparency, globals);
    case 'direct-volume':
      return DirectVolumeRenderable(
        ctx,
        o.id,
        o.values as DirectVolumeValues,
        o.state,
        o.materialId,
        transparency,
        globals,
      );
    case 'image':
      return ImageRenderable(ctx, o.id, o.values as ImageValues, o.state, o.materialId, transparency, globals);
    case 'gaussian-splats':
      return GaussianSplatsRenderable(
        ctx,
        o.id,
        o.values as GaussianSplatsValues,
        o.state,
        o.materialId,
        transparency,
        globals,
      );
    case 'texture-mesh':
      return TextureMeshRenderable(
        ctx,
        o.id,
        o.values as TextureMeshValues,
        o.state,
        o.materialId,
        transparency,
        globals,
      );
  }
  assertUnreachable(o.type);
}
