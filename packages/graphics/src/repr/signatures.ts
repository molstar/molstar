/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Geometry, GeometryUtils } from '@molstar/graphics/geo/geometry/geometry';
import { getColorTypeDefine } from '@molstar/graphics/geo/geometry/color-data';
import type { ColorType } from '@molstar/graphics/theme/color';
import { getSizeTypeDefine } from '@molstar/graphics/geo/geometry/size-data';
import type { SizeType } from '@molstar/graphics/theme/size';
import { getRenderableProgramSource, type RenderObjectType } from '@molstar/graphics/gl/render-object';
import { isComputeIsosurfaceSupported } from '@molstar/graphics/gl/compute/marching-cubes/kernels';
import { isArenaSmoothingPerVertex } from '@molstar/graphics/geo/geometry/texture-mesh/color-smoothing';
import { canCullOnGpu, isMergeableType } from '@molstar/graphics/gl/renderable/merged';
import {
  ContextDefines,
  getSchemaLinearTextures,
  getSignatureKey,
  mergeSignatures,
  type ObjectSignature,
} from '@molstar/graphics/gl/precompile';
import { hasItemClasses } from '@molstar/graphics/gl/compute/cell-cull';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import { getQualityProps } from './util.js';
import {
  getCulledDrawCount,
  type GpuCullingValue,
  resolveGpuCulling,
  type VisualQuality,
} from '@molstar/graphics/geo/geometry/base';

type DefineValue = string | number | boolean;

/** Values a define may take, each combination with the other defines' values gives a signature */
export type SignatureDefines = { readonly [define: string]: readonly DefineValue[] };

/**
 * What the signatures of a representation's objects depend on besides its props, without data: the context the objects
 * are drawn in (capabilities choose visuals, e.g. impostors or GPU surfaces), the themes and the layers set on the
 * representation (overpaint, transparency, ...)
 */
export interface SignatureContext {
  readonly graphics?: GraphicsContext;
  /** color types the color theme may give (its granularity, see `getColorThemeSignature`) */
  readonly color: {
    readonly types: readonly ColorType[];
    readonly palette: boolean;
    readonly preferSmoothing: boolean;
  };
  /** size types the size theme may give */
  readonly size: { readonly types: readonly SizeType[] };
  readonly layers: {
    readonly overpaint: boolean;
    readonly transparency: boolean;
    readonly emissive: boolean;
    readonly substance: boolean;
    readonly clipping: boolean;
    readonly wiggle: boolean;
  };
  /**
   * The representation's data (e.g. its structure) where known, as when its transform applies: what data decides is
   * then resolved (quality, the visuals' choices, merging) instead of taken every way params allow
   */
  readonly data?: unknown;
}

export const NoSignatureLayers: SignatureContext['layers'] = {
  overpaint: false,
  transparency: false,
  emissive: false,
  substance: false,
  clipping: false,
  wiggle: false,
};

/** The color types of a granularity: 'instance' also as 'group' (objects that can't be instanced, see `createColors`) */
export function getColorTypes(granularity: ColorType): ColorType[] {
  return granularity === 'instance' ? ['instance', 'group'] : [granularity];
}

/** The color types a theme may give, see `getColorTypes` */
export function getColorThemeSignature(theme: ColorTheme<any, any>): SignatureContext['color'] {
  return {
    types: getColorTypes(theme.granularity),
    palette: !!theme.palette,
    preferSmoothing: !!theme.preferSmoothing,
  };
}

export function getSizeThemeSignature(theme: SizeTheme<any>): SignatureContext['size'] {
  return { types: [theme.granularity] };
}

/**
 * The color type smoothing gives for `type`: with a context a grid, else colors interpolated per vertex (see
 * `calcMeshColorSmoothing`); `perVertex` sampled per vertex with a context (surfaces in the vertex arena,
 * `isArenaSmoothingPerVertex`)
 */
function getSmoothedColorType(type: ColorType, graphics?: GraphicsContext, perVertex = false): ColorType | undefined {
  const grid = !!graphics && !perVertex;
  if (type === 'group') return grid ? 'volume' : 'vertex';
  if (type === 'groupInstance') return grid ? 'volumeInstance' : 'vertexInstance';
}

/**
 * Whether colors of `props` may be smoothed: not at a resolution of 3 or coarser (`getColorSmoothingProps`), which a
 * surface's grid only coarsens (`getReasonableResolution`); the grid's own resolution, which also decides, is data.
 * Why: a surface that may smooth into grids doesn't merge (`UnitsRepresentation`: texture meshes not sampled per vertex),
 * so the coarse surfaces of large structures by a theme that prefers smoothing (element symbol, secondary structure)
 * were drawn an object a unit, smoothed nowhere
 */
export function maySmooth(props: PD.Values<any>, ctx: { readonly color: { readonly preferSmoothing?: boolean } }) {
  const smoothColors = props.smoothColors as { name: string } | undefined;
  if (!smoothColors) return false;
  if (typeof props.resolution === 'number' && props.resolution >= 3) return false;
  return smoothColors.name === 'on' || (smoothColors.name === 'auto' && ctx.color.preferSmoothing);
}

const LayersPreferSmoothing = { color: { preferSmoothing: true } };

/** Every combination of the alternatives' values with `base` */
function expand(base: { [k: string]: DefineValue }, alternatives: [string, readonly DefineValue[]][]) {
  let result = [base];
  for (const [k, values] of alternatives) {
    const next: { [k: string]: DefineValue }[] = [];
    for (const r of result) for (const v of values) next.push({ ...r, [k]: v });
    result = next;
  }
  return result;
}

/**
 * The signatures of the objects of geometry `utils`' kind that `props` give in `ctx`: the define values of an empty
 * geometry with the props, and for what data decides (color, size and marker types, the layers' presence and types,
 * smoothing) every value it may take; `visualDefines` adds what a visual decides (e.g. varying groups)
 */
export function getGeometrySignatures<G extends Geometry>(
  utils: GeometryUtils<G>,
  props: PD.Values<any>,
  ctx: SignatureContext,
  visualDefines?: SignatureDefines,
): ObjectSignature[] {
  const geometry = utils.createEmpty();
  const kind: RenderObjectType = geometry.kind;
  const source = getRenderableProgramSource({ type: kind, merged: false });
  if (!source) return [];
  const { schema } = source;
  const values = utils.createValuesSimple(geometry, props, Color(0), 1) as unknown as {
    [k: string]: { ref: { value: unknown } } | undefined;
  };
  const base: { [k: string]: DefineValue } = {};
  for (const k of Object.keys(schema)) {
    if (schema[k].type !== 'define' || k === 'dRenderVariant' || ContextDefines.has(k)) continue;
    const value = values[k]?.ref.value;
    if (typeof value === 'string' || typeof value === 'number' || typeof value === 'boolean') base[k] = value;
  }

  const smoothable = kind === 'mesh' || kind === 'texture-mesh';
  const smooth = smoothable && maySmooth(props, ctx);
  // layers smooth whatever the theme prefers (`Visual.setOverpaint` and the others), so a merged surface's are per vertex
  // where its colors are not smoothed (a theme by chain)
  const smoothLayers = smoothable && maySmooth(props, LayersPreferSmoothing);
  // texture meshes in the vertex arena sampled per vertex (data by vertex written on the GPU), not into grids
  const { graphics } = ctx;
  const arenaPerVertex =
    kind === 'texture-mesh' &&
    !!graphics &&
    isComputeIsosurfaceSupported(graphics) &&
    isArenaSmoothingPerVertex(graphics);
  // as define values: the types read by index share one (`getColorTypeDefine`)
  const colorTypes = new Set<DefineValue>(ctx.color.types.map(getColorTypeDefine));
  if (smooth) {
    for (const t of ctx.color.types) {
      const s = getSmoothedColorType(t, ctx.graphics, arenaPerVertex);
      if (s) colorTypes.add(getColorTypeDefine(s));
    }
  }
  // instance and groupInstance share a define (`getLayerTypeDefine`), the instance granularity is a uniform
  const layerTypes = smoothLayers
    ? ['texture', graphics && !arenaPerVertex ? 'volumeInstance' : 'vertexInstance']
    : ['texture'];
  const { layers } = ctx;
  const alternatives: [string, readonly DefineValue[]][] = [
    ['dColorType', [...colorTypes]],
    ['dUsePalette', [ctx.color.palette]],
    ['dSizeType', [...new Set(ctx.size.types.map(getSizeTypeDefine))]],
    ['dOverpaint', [layers.overpaint]],
    ['dTransparency', [layers.transparency]],
    ['dEmissive', [layers.emissive]],
    ['dSubstance', [layers.substance]],
    ['dClipping', [layers.clipping]],
    ['dWiggle', [layers.wiggle]],
  ];
  // a layer's type is that of its default (empty) data unless it is set
  if (layers.overpaint) alternatives.push(['dOverpaintType', layerTypes]);
  if (layers.transparency) alternatives.push(['dTransparencyType', layerTypes]);
  if (layers.emissive) alternatives.push(['dEmissiveType', layerTypes]);
  if (layers.substance) alternatives.push(['dSubstanceType', layerTypes]);
  // grids are 3d textures where supported (`createDirectVolume`, the Gaussian density)
  if (kind === 'direct-volume')
    alternatives.push(['dGridTexType', [ctx.graphics?.capabilities.texture3d ? '3d' : '2d']]);
  // texture meshes are extracted into chunks where compute isosurfaces are supported (`TextureMesh.createFromArena`)
  if (kind === 'texture-mesh') {
    alternatives.push(['dIsoArena', [!!ctx.graphics && isComputeIsosurfaceSupported(ctx.graphics)]]);
  }
  if (visualDefines) for (const k of Object.keys(visualDefines)) alternatives.push([k, visualDefines[k]]);

  const doubleSided = !!values.uDoubleSided?.ref.value;
  // how the objects may draw: by the props' alpha and emission, any way the layers allow
  const alpha = (values.alpha?.ref.value as number | undefined) ?? 1;
  const opaque = alpha === 1;
  const transparent = alpha < 1 || layers.transparency;
  const emissive = ((values.uEmissive?.ref.value as number | undefined) ?? 0) > 0 || layers.emissive;
  const signatures: ObjectSignature[] = [];
  const present = alternatives.filter(([k]) => schema[k]?.type === 'define');
  for (const defines of expand(base, present)) {
    signatures.push({
      type: kind,
      merged: false,
      defines,
      linearTextures: getSchemaLinearTextures(schema, defines),
      doubleSided,
      hasReflection: false,
      opaque,
      transparent,
      emissive,
    });
  }
  return signatures;
}

/**
 * `signatures` and their merged variants where the objects merge: two or more (by `counts`), an object alone culled on
 * the GPU (`gpuCulling` on, or 'auto' by `counts`: taken as culled on the CPU without them, large objects compiling
 * while they build), or all of them (`all`: a units representation's, a merged visual of every kind that merges; its
 * plain signatures those of the types that do not merge alone)
 */
export function withMergedSignatures(
  signatures: readonly ObjectSignature[],
  props: { readonly gpuCulling?: unknown },
  /**
   * the objects' counts where the data is known (`mergeRenderObjectsByType`: per type, the objects and their
   * instances): 'auto' resolved
   */
  counts?: {
    readonly objects: number;
    readonly instances: number;
    /** the levels of an object, a draw each or by class (`getCulledDrawCount`): its levels of detail (`lodLevels`), at least one */
    readonly levels: number;
    /** the spheres of all instances, were the objects spheres (`resolveGpuCulling`) */
    readonly spheres?: number;
    readonly graphics?: GraphicsContext;
  },
  all = false,
  /** the context where `counts` are not known (`all`: whether its spheres are culled for the sphere raster) */
  graphics?: GraphicsContext,
): ObjectSignature[] {
  let gpuOf = (_type: string) => props.gpuCulling === true;
  // spheres merged anyway, 'auto': culled for the raster at any count where the device has it (`resolveMergedCulling`)
  const forRaster = (merged: boolean, g: GraphicsContext | undefined) =>
    merged && props.gpuCulling === 'auto' && canCullOnGpu(g) && !!g?.capabilities.atomicMinMax64;
  let gpuSpheres = gpuOf('spheres') || forRaster(all, graphics);
  let merge = all || gpuOf('');
  if (counts) {
    const { objects, instances, levels, spheres, graphics } = counts;
    const resolve = (type: string, rasterSpheres = 0) =>
      canCullOnGpu(graphics) &&
      resolveGpuCulling(
        (props.gpuCulling ?? false) as GpuCullingValue,
        instances,
        getCulledDrawCount(type, objects, levels),
        rasterSpheres,
      );
    gpuOf = resolve;
    gpuSpheres = graphics?.capabilities.atomicMinMax64
      ? resolve('spheres', spheres ?? 0) || ((spheres ?? 0) > 0 && forRaster(all || objects >= 2, graphics))
      : resolve('spheres');
    merge = all || resolve('') || gpuSpheres || objects >= 2;
  }
  if (!merge) return [...signatures];
  // both where not all: the objects' values may not merge (`canMergeRenderObjects`, known once built)
  const out: ObjectSignature[] = [];
  // the spheres' count where they are culled for the raster alone: its `auto` takes them by it
  const rasterSpheres = !gpuOf('spheres') && gpuSpheres ? counts?.spheres : undefined;
  for (const s of signatures) {
    let merged = getMergedSignature(s, s.type === 'spheres' ? gpuSpheres : gpuOf(s.type));
    if (merged?.gpuCulled && counts && hasItemClasses(s.type, counts.objects)) {
      // tubes merge by their finest grid: the few of long chains an object of their own, not by class (a cellpack model's
      // 549 targets by class, 17 and 2 not)
      if (s.type === 'tubes') out.push(merged);
      merged = { ...merged, itemClasses: true };
    }
    if (merged && s.type === 'spheres' && rasterSpheres !== undefined) merged = { ...merged, rasterSpheres };
    if (!all || !merged) out.push(s);
    if (merged) out.push(merged);
  }
  return out;
}

const MergedMeshLayerTypes = ['dOverpaintType', 'dTransparencyType', 'dEmissiveType', 'dSubstanceType'] as const;

/** The signature of `s`'s objects merged, where their type merges and their values allow it (`canMergeValues`) */
function getMergedSignature(s: ObjectSignature, gpuCulled: boolean): ObjectSignature | undefined {
  if (!isMergeableType(s.type)) return;
  // texture meshes merge only in the vertex arena (`canMergeValues`: WebGL's, in textures, are drawn plain)
  if (s.type === 'texture-mesh' && s.defines.dIsoArena !== true) return;
  // geometries in the vertex arena merge as texture meshes and lines (`canMergeValues`), not smoothed into grids (per
  // surface, where not sampled per vertex: `UnitsRepresentation` merges none then)
  if (s.defines.dIsoArena === true) {
    if ((s.type !== 'texture-mesh' && s.type !== 'lines') || s.defines.dColorType === 'grid') return;
    if (MergedMeshLayerTypes.some((k) => s.defines[k] === 'volumeInstance')) return;
  }
  const source = getRenderableProgramSource({ type: s.type, merged: true });
  if (!source) return;
  const defines: { [k: string]: DefineValue } = { ...s.defines, dSegmented: true };
  // a merged mesh's smoothed colors and layers are per vertex (sampled into its storage, `calcMeshColorSmoothing`
  // without a grid object), never grids: the drawn variant, not the per-group visuals'
  if (s.type === 'mesh') {
    if (defines.dColorType === 'grid') defines.dColorType = 'texture';
    for (const k of MergedMeshLayerTypes) if (defines[k] === 'volumeInstance') defines[k] = 'vertexInstance';
  }
  const linearTextures = getSchemaLinearTextures(source.schema, defines);
  return { ...s, merged: true, defines, linearTextures, gpuCulled };
}

/** `signatures` without duplicates, the draw flags of those of the same key merged (`mergeSignatures`) */
export function uniqueSignatures(signatures: Iterable<ObjectSignature>): ObjectSignature[] {
  const map = new Map<string, ObjectSignature>();
  for (const s of signatures) {
    const key = getSignatureKey(s);
    const known = map.get(key);
    map.set(key, known ? mergeSignatures(known, s) : s);
  }
  return [...map.values()];
}

/**
 * Surfaces keep groups varying across triangles where flat interpolation is supported, else they make them uniform
 * (`Mesh.uniformTriangleGroup`)
 */
/**
 * The define values a visual decides (`signatureDefines`), with the vertex arena's where its geometries are always drawn
 * from it (`arena`)
 */
export function getVisualSignatureDefines<P>(
  builder: {
    readonly arena?: true;
    readonly signatureDefines?: (props: P, graphics?: GraphicsContext) => SignatureDefines;
  },
  props: P,
  graphics?: GraphicsContext,
): SignatureDefines | undefined {
  const defines = builder.signatureDefines?.(props, graphics);
  return builder.arena ? { ...defines, dIsoArena: [true] } : defines;
}

export function getSurfaceSignatureDefines(_props: unknown, graphics?: GraphicsContext): SignatureDefines {
  return { dVaryingGroup: [!graphics || graphics.capabilities.flatInterpolation] };
}

/**
 * The signatures `get` gives for the quality props `props` resolve to (`getQualityProps`, as representations apply
 * them): 'auto' quality, which data decides, as medium (low only for large structures, which compile while they build;
 * the qualities differ in double-sidedness)
 */
export function getQualitySignatures<P extends { quality?: VisualQuality }>(
  props: P,
  get: (props: P) => ObjectSignature[],
  /** the data where known (`SignatureContext.data`): 'auto' resolved by it, as the representation does */
  data?: unknown,
): ObjectSignature[] {
  if (data !== undefined) return get({ ...props, ...getQualityProps(props, data) });
  const quality: VisualQuality = !props.quality || props.quality === 'auto' ? 'medium' : props.quality;
  return get({ ...props, ...getQualityProps({ ...props, quality }) });
}
