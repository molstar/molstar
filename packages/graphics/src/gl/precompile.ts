/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { canUseInstanceStorage, hasStoredInstancePoses, InstanceStorageDefine } from './instance-storage.js';
import { ValueCell } from '@molstar/core/util';
import type { GraphicsContext } from './context.js';
import {
  getRenderableKind,
  getRenderableProgramSource,
  type GraphicsRenderObject,
  isMergedRenderObject,
  type RenderableKind,
} from './render-object.js';
import { getDefineLookup, isUsed, type RenderableSchema } from './renderable/schema.js';
import { canCullOnGpu } from './renderable/merged.js';
import { getOccluderGrid } from './occluder-grid.js';
import { MergedCullKernels } from './renderable/merged-culler.js';
import type { KernelRequest } from './compute.js';
import { isSplatSortSupported, SplatSortKernels } from './compute/splat-sort.js';
import type { ProgramItem, Transparency } from './render-item.js';
import { type GraphicsRenderable, hasLevelBandByPart, type LodLevelsValue } from './renderable.js';
import type { GlobalDefines } from './renderable/schema.js';
import type { DefineType, DefineValues } from './shader-code.js';

/**
 * What the programs of a render object depend on, without its data: its kind (schema and shader code), its define
 * values and what selects its render states (`renderer.collect`); no render variant, transparency mode, render state or
 * target, which the context and the props that draw it give. Plain data, the entries of a precompile list.
 */
export interface ObjectSignature extends RenderableKind {
  /** the values of the schema's defines, without the render variant and the context's (`ContextDefines`) */
  readonly defines: { readonly [k: string]: string | number | boolean };
  /** the textures read with linear filtering (`RenderItem.getLinearTextures`) */
  readonly linearTextures: readonly string[];
  readonly doubleSided: boolean;
  readonly hasReflection: boolean;
  /**
   * How the object may draw, which selects the passes it is drawn in (`renderer.collectSignatures`): opaque (alpha 1,
   * not fully transparent), transparent (alpha below 1 or a transparency layer), emissive; not part of the key,
   * signatures of the same key merge them (`mergeSignatures`)
   */
  readonly opaque: boolean;
  readonly transparent: boolean;
  readonly emissive: boolean;
  /**
   * Culled on the GPU (a merged object's `gpuCulling`): its programs the culled variant (`dCulled`, `CulledSchema`) where
   * the context culls on the GPU, the culling's kernels prepared with them; part of the key of merged objects (culled and
   * unculled objects draw with different programs). Unset in lists derived from params where it depends on the
   * instances
   */
  readonly gpuCulled?: boolean;
  /**
   * Of an object culled on the GPU: its items drawn by class (`hasItemClasses`: by its members), another program
   * (`dItemClasses`) where the context culls on the GPU; part of the key with `gpuCulled`. Unset where the members are
   * not known (a list derived without the data)
   */
  readonly itemClasses?: boolean;
  /**
   * Of a surface in the vertex arena culled on the GPU: drawn by class (`dIsoClasses`), its members' copies told apart
   * from the draws (`MergedWants.drawn`); part of the key with `gpuCulled`
   */
  readonly isoClasses?: boolean;
  /**
   * Its levels' band taken by each part's distance (`hasLevelBandByPart`), another program (`dLevelBand`); part of the
   * key
   */
  readonly levelBand?: boolean;
  /**
   * Of spheres culled on the GPU for the sphere raster alone (`Renderable.rasterSpheres`): their count, which the
   * raster's `auto` takes them by (`AutoGpuCullingMinRasterSpheres`); not part of the key. Unset where not known (a
   * list derived without the data)
   */
  readonly rasterSpheres?: number;
  /**
   * Holds many poses (`hasStoredInstancePoses`): its programs read the instances from storage where the context does
   * (`dInstanceStorage`, `instance-storage.ts`) and it is not culled on the GPU; part of the key. Unset in lists
   * derived from params
   */
  readonly instancePoses?: boolean;
  /**
   * May have an occluder grid (`setOccluderGrid`): a frame with it may be traced by the program that reads one; not part
   * of the key
   */
  readonly occluderGrid?: boolean;
}

/** How an object with `values` (its final alpha, `uAlpha`) draws now, see `ObjectSignature.opaque` */
function getDrawFlags(values: { [k: string]: ValueCell<unknown> | undefined }) {
  const alpha = (values.uAlpha?.ref.value as number) ?? 1;
  const transparency = (values.transparencyAverage?.ref.value as number) ?? 0;
  const emissive =
    ((values.emissiveAverage?.ref.value as number) ?? 0) + ((values.uEmissive?.ref.value as number) ?? 0);
  return {
    opaque: alpha === 1 && transparency !== 1,
    transparent: alpha < 1 || transparency > 0,
    emissive: emissive > 0,
  };
}

/** What selects the programs of an object's levels and classes, see `ObjectSignature.levelBand`, `isoClasses` */
function getLevelFlags(values: { [k: string]: ValueCell<unknown> | undefined }) {
  return {
    ...(values.gpuCullingIsoClasses?.ref.value ? { isoClasses: true } : {}),
    ...(hasLevelBandByPart(values.lodLevels?.ref.value as LodLevelsValue | undefined) ? { levelBand: true } : {}),
  };
}

/** `a` with the draw flags of `b` added (signatures of the same key) */
export function mergeSignatures(a: ObjectSignature, b: ObjectSignature): ObjectSignature {
  const rasterSpheres = maxRasterSpheres(a.rasterSpheres, b.rasterSpheres);
  if (
    (a.opaque || !b.opaque) &&
    (a.transparent || !b.transparent) &&
    (a.emissive || !b.emissive) &&
    (a.occluderGrid || !b.occluderGrid) &&
    rasterSpheres === a.rasterSpheres
  ) {
    return a;
  }
  return {
    ...a,
    opaque: a.opaque || b.opaque,
    transparent: a.transparent || b.transparent,
    emissive: a.emissive || b.emissive,
    occluderGrid: a.occluderGrid || b.occluderGrid,
    rasterSpheres,
  };
}

/** the larger count, unknown where either is (it may be any) */
function maxRasterSpheres(a: number | undefined, b: number | undefined) {
  return a === undefined || b === undefined ? undefined : Math.max(a, b);
}

/**
 * The defines a context sets for all objects (`GlobalDefines`): not in signatures, taken from the context that prepares
 * one
 */
export const ContextDefines = new Set<string>(['dLightCount', 'dColorMarker', 'dLinearColor', 'dEnvironment']);

/** The signature of `renderable`, `undefined` if it wasn't created from a render object (see `createRenderable`) */
export function getObjectSignature(renderable: GraphicsRenderable): ObjectSignature | undefined {
  const kind = getRenderableKind(renderable);
  const source = kind && getRenderableProgramSource(kind);
  if (!kind || !source) return;
  const defines = getDefines(source.schema, renderable.values as { [k: string]: ValueCell<unknown> | undefined });
  return {
    type: kind.type,
    merged: kind.merged,
    defines,
    linearTextures: getUsedTextures(source.schema, defines, renderable.renderItem.getLinearTextures?.() ?? []).sort(),
    doubleSided: !!renderable.values.uDoubleSided?.ref.value,
    hasReflection: !!renderable.values.hasReflection?.ref.value,
    ...getDrawFlags(renderable.values as { [k: string]: ValueCell<unknown> | undefined }),
    gpuCulled: !!renderable.values.gpuCulling?.ref.value,
    itemClasses: !!renderable.values.gpuCullingItemClasses?.ref.value,
    ...getLevelFlags(renderable.values as { [k: string]: ValueCell<unknown> | undefined }),
    ...(renderable.rasterSpheres !== undefined ? { rasterSpheres: renderable.rasterSpheres } : {}),
    instancePoses: hasStoredInstancePoses(renderable.values),
    ...(getOccluderGrid(renderable.state) ? { occluderGrid: true } : {}),
  };
}

type DefineValue = string | number | boolean;

/** Those of `textures` used with `defines` (see `isUsed`) */
function getUsedTextures(
  schema: RenderableSchema,
  defines: { readonly [k: string]: DefineValue },
  textures: readonly string[],
) {
  const names: string[] = [];
  for (const [k, v] of Object.entries(defines)) {
    if (typeof v === 'string') names.push(`${k}_${v}`);
    else if (v !== false) names.push(k);
  }
  const lookup = getDefineLookup(names);
  return textures.filter((k) => {
    const spec = schema[k];
    return spec?.type === 'texture' && isUsed(spec, lookup);
  });
}

/** The textures read with linear filtering: linear in `schema` and used with `defines` (see `isUsed`) */
export function getSchemaLinearTextures(schema: RenderableSchema, defines: { readonly [k: string]: DefineValue }) {
  const linear = Object.keys(schema).filter((k) => {
    const spec = schema[k];
    return spec.type === 'texture' && spec.filter === 'linear';
  });
  return getUsedTextures(schema, defines, linear).sort();
}

/** per program schema its defines a signature takes (`getDefines`), once: a schema has hundreds of keys */
const signatureDefineKeys = new WeakMap<RenderableSchema, readonly string[]>();
function getSignatureDefineKeys(schema: RenderableSchema) {
  let keys = signatureDefineKeys.get(schema);
  if (!keys) {
    keys = Object.keys(schema).filter(
      (k) =>
        schema[k].type === 'define' &&
        k !== 'dRenderVariant' &&
        !ContextDefines.has(k) &&
        // by the context where a program item is made (`createSignatureProgramItem`: `gpuCulled` and a culler's
        // support)
        k !== 'dCulled' &&
        k !== 'dCulledPaged' &&
        k !== 'dLevelBand' &&
        k !== 'dCopyMarkers' &&
        k !== 'dCopyLayers' &&
        k !== 'dLevels' &&
        k !== 'dIsoClasses' &&
        k !== 'dItemClasses' &&
        k !== InstanceStorageDefine,
    );
    signatureDefineKeys.set(schema, keys);
  }
  return keys;
}

function getDefines(schema: RenderableSchema, values: { [k: string]: ValueCell<unknown> | undefined }) {
  const defines: { [k: string]: DefineValue } = {};
  for (const k of getSignatureDefineKeys(schema)) {
    const value = values[k]?.ref.value;
    if (typeof value === 'string' || typeof value === 'number' || typeof value === 'boolean') defines[k] = value;
  }
  return defines;
}

/** The values a signature reads besides the defines (`getObjectSignature`, `getDrawFlags`) */
const SignatureValueKeys = [
  'uDoubleSided',
  'hasReflection',
  'uAlpha',
  'transparencyAverage',
  'emissiveAverage',
  'uEmissive',
  'gpuCulling',
  'gpuCullingItemClasses',
  'gpuCullingIsoClasses',
  'lodLevels',
  'instancePoses',
] as const;

/**
 * the schema of a renderable's kind's programs, once a kind: by its type, merged or not (a kind is an object of each
 * renderable's, and a merged kind's program source is made at each call)
 */
const kindSchemas = new Map<string, RenderableSchema | null>();
const mergedKindSchemas = new Map<string, RenderableSchema | null>();
function getSignatureSchema(renderable: GraphicsRenderable) {
  const kind = getRenderableKind(renderable);
  if (!kind) return undefined;
  const schemas = kind.merged ? mergedKindSchemas : kindSchemas;
  let schema = schemas.get(kind.type);
  if (schema === undefined) schemas.set(kind.type, (schema = getRenderableProgramSource(kind)?.schema ?? null));
  return schema ?? undefined;
}

/**
 * The cells `renderable`'s signature is made of (`getObjectSignature`: its defines and the values it reads), with their
 * versions: the same cells at the same versions the same signature (its linear textures by its defines)
 */
function getSignatureInputs(renderable: GraphicsRenderable) {
  const schema = getSignatureSchema(renderable);
  if (!schema) return undefined;
  const values = renderable.values as { [k: string]: ValueCell<unknown> | undefined };
  const cells: (ValueCell<unknown> | undefined)[] = [];
  for (const k of getSignatureDefineKeys(schema)) cells.push(values[k]);
  for (const k of SignatureValueKeys) cells.push(values[k]);
  return { cells, versions: cells.map((c) => c?.ref.version ?? -1) };
}

/**
 * whether `renderable`'s signature inputs are still `inputs` (its cells and their versions as recorded), read in place:
 * nothing made (a representation's objects all recorded again on each of its updates: a hover)
 */
function hasSameInputs(renderable: GraphicsRenderable, inputs: ReturnType<typeof getSignatureInputs>) {
  const schema = inputs && getSignatureSchema(renderable);
  if (!schema) return false;
  const values = renderable.values as { [k: string]: ValueCell<unknown> | undefined };
  const { cells, versions } = inputs;
  let i = 0;
  for (const k of getSignatureDefineKeys(schema)) {
    const c = values[k];
    if (i >= cells.length || cells[i] !== c || versions[i] !== (c?.ref.version ?? -1)) return false;
    i += 1;
  }
  for (const k of SignatureValueKeys) {
    const c = values[k];
    if (i >= cells.length || cells[i] !== c || versions[i] !== (c?.ref.version ?? -1)) return false;
    i += 1;
  }
  return i === cells.length;
}

/**
 * The signature of a render object from its values, without a renderable (and so without a graphics context): its
 * linear textures by the schema (`getSchemaLinearTextures`), not by the textures a render item binds
 */
export function getRenderObjectSignature(object: GraphicsRenderObject): ObjectSignature | undefined {
  const kind = { type: object.type, merged: isMergedRenderObject(object) };
  const source = getRenderableProgramSource(kind);
  if (!source) return;
  const values = object.values as unknown as { [k: string]: ValueCell<unknown> | undefined };
  const defines = getDefines(source.schema, values);
  return {
    ...kind,
    defines,
    linearTextures: getSchemaLinearTextures(source.schema, defines),
    doubleSided: !!values.uDoubleSided?.ref.value,
    hasReflection: !!values.hasReflection?.ref.value,
    ...getDrawFlags(values),
    gpuCulled: !!values.gpuCulling?.ref.value,
    itemClasses: !!values.gpuCullingItemClasses?.ref.value,
    ...getLevelFlags(values),
    instancePoses: hasStoredInstancePoses(values as Parameters<typeof hasStoredInstancePoses>[0]),
    ...(getOccluderGrid(object.state) ? { occluderGrid: true } : {}),
  };
}

/** A key equal for equal signatures, to deduplicate them */
export function getSignatureKey(signature: ObjectSignature) {
  const defines = Object.keys(signature.defines)
    .sort()
    .map((k) => `${k}=${signature.defines[k]}`)
    .join(',');
  return [
    signature.type,
    signature.merged ? 'merged' : '',
    defines,
    signature.linearTextures.join(','),
    signature.doubleSided ? 'double' : '',
    signature.hasReflection ? 'reflection' : '',
    signature.merged && signature.gpuCulled ? 'gpu-culled' : '',
    signature.merged && signature.gpuCulled && signature.itemClasses ? 'item-classes' : '',
    signature.merged && signature.gpuCulled && signature.isoClasses ? 'iso-classes' : '',
    signature.levelBand ? 'level-band' : '',
    signature.instancePoses ? 'poses' : '',
  ].join('|');
}

/**
 * The programs of `signature` in `graphics` (see `GraphicsContext.createProgramItem`), for objects drawn with
 * `transparency`; the context's own defines (light count, color marker) from `globals`. `undefined` for a kind the
 * renderables don't know
 */
export function createSignatureProgramItem(
  graphics: GraphicsContext,
  signature: ObjectSignature,
  transparency: Transparency,
  globals: GlobalDefines,
): ProgramItem | undefined {
  const source = getRenderableProgramSource(signature);
  if (!source) return;
  // in schema order, as render items have them: WebGL keys its programs by the defines in order
  const defineValues: DefineValues = {};
  for (const k of Object.keys(source.schema)) {
    if (source.schema[k].type !== 'define' || k === 'dRenderVariant') continue;
    // culled programs where the object is culled on the GPU in this context (its culler sets it, `CulledSchema`), not
    // as recorded (a list recorded where it was not)
    const gpuCulled = !!signature.merged && !!signature.gpuCulled && canCullOnGpu(graphics);
    // a page store's culled programs (`dCulledPaged`) and a list's copies' markers and layers (`dCopyMarkers`,
    // `dCopyLayers`) not of params: its objects compile theirs as they come; splats in the order of the GPU's sort
    // where it runs in this context (its kernels prepared with them, `Canvas3DPreparer.precompile`), not as recorded
    // (before their first sort); a direct volume's coarser levels (`dLevels`) by a view
    const value =
      k === 'dCulled'
        ? !!signature.gpuCulled && canCullOnGpu(graphics)
        : k === 'dSplatGpuOrder'
          ? !signature.defines.dSplatLight && !!graphics.compute && isSplatSortSupported(graphics.compute)
          : k === 'dCulledPaged' || k === 'dCopyMarkers' || k === 'dCopyLayers' || k === 'dLevels'
            ? false
            : k === 'dLevelBand'
              ? !!signature.levelBand
              : k === 'dIsoClasses'
                ? gpuCulled && !!signature.isoClasses
                : k === 'dItemClasses'
                  ? gpuCulled && !!signature.itemClasses
                  : k === InstanceStorageDefine
                    ? !!signature.instancePoses && !gpuCulled && canUseInstanceStorage(graphics)
                    : ContextDefines.has(k)
                      ? (globals[k as keyof GlobalDefines] ?? (k === 'dEnvironment' ? 'off' : undefined))
                      : signature.defines[k];
    // number defines (e.g. counts) are define values as well, see `getWgslDefines`
    if (value !== undefined) defineValues[k] = ValueCell.create(value as DefineType);
  }
  return graphics.createProgramItem(
    'triangles',
    source.shaderCode,
    source.schema,
    defineValues,
    signature.linearTextures,
    transparency,
  );
}

/**
 * The objects a scene drew (or will draw), as signatures: what `Canvas3D.precompile` prepares the programs and pipelines
 * of, for given props, before the objects exist (e.g. the snapshots of a state, before they are applied)
 */
export interface PrecompileList {
  readonly objects: readonly ObjectSignature[];
}

/** Records the signatures of renderables, deduplicated, since the last reset */
export class PrecompileRecorder {
  private readonly signatures = new Map<string, ObjectSignature>();
  private recorded = new WeakSet<GraphicsRenderable>();
  /** each renderable's signature when last recorded, kept across `reset` (what `recordAgain` compares) */
  private readonly keys = new WeakMap<GraphicsRenderable, string>();
  /**
   * each renderable's signature's cells and versions when last recorded: none changed, its signature the same, not
   * made again (a representation's objects all recorded again on each of its updates: a state set, a hover)
   */
  private readonly inputs = new WeakMap<GraphicsRenderable, ReturnType<typeof getSignatureInputs>>();

  /** records the renderables not recorded before, or since `invalidate` */
  record(renderables: Iterable<GraphicsRenderable>) {
    for (const r of renderables) {
      if (this.recorded.has(r)) continue;
      this.add(r);
    }
  }

  /**
   * records the renderables again, recorded before or not, e.g. after their values were updated (defines may have
   * changed); whether the signature of one of them changed (programs it may not have yet)
   */
  recordAgain(renderables: Iterable<GraphicsRenderable>) {
    let changed = false;
    for (const r of renderables) {
      if (this.add(r)) changed = true;
    }
    return changed;
  }

  /** whether `r`'s signature differs from when it was last recorded */
  private add(r: GraphicsRenderable) {
    this.recorded.add(r);
    const last = this.keys.get(r);
    // its signature as recorded (and still among them: not reset since), its inputs compared in place
    if (last !== undefined && this.signatures.has(last) && hasSameInputs(r, this.inputs.get(r))) return false;
    this.inputs.set(r, getSignatureInputs(r));
    const signature = getObjectSignature(r);
    if (!signature) return false;
    const key = getSignatureKey(signature);
    const changed = this.keys.get(r) !== key;
    this.keys.set(r, key);
    const recorded = this.signatures.get(key);
    this.signatures.set(key, recorded ? mergeSignatures(recorded, signature) : signature);
    return changed;
  }

  /** the next `record` takes the renderables again, e.g. after their values were updated (defines may have changed) */
  invalidate() {
    this.recorded = new WeakSet();
  }

  /** forgets what was recorded */
  reset() {
    this.signatures.clear();
    this.invalidate();
  }

  get size() {
    return this.signatures.size;
  }

  getList(): PrecompileList {
    return { objects: [...this.signatures.values()] };
  }
}

/**
 * The kernels drawing an object of `signature` dispatches (its culling's where it is culled on the GPU, as
 * `createSignatureProgramItem` decides; Gaussian splats' sort where compute shaders run it), for
 * `Renderer.collectSignatures`
 */
export function getSignatureKernels(
  ctx: GraphicsContext,
  signature: ObjectSignature,
): readonly KernelRequest[] | undefined {
  if (signature.type === 'gaussian-splats') {
    // none that add light: they have no order
    if (signature.defines.dSplatLight) return undefined;
    return ctx.compute && isSplatSortSupported(ctx.compute) ? SplatSortKernels : undefined;
  }
  return signature.merged && signature.gpuCulled && canCullOnGpu(ctx) ? MergedCullKernels : undefined;
}
