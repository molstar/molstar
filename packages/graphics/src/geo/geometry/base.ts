/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { RenderableState } from '@molstar/graphics/gl/renderable';
import { ValueCell } from '@molstar/core/util';
import { clamp } from '@molstar/core/math/interpolate';
import type { BaseValues } from '@molstar/graphics/gl/renderable/schema';
import { getLodShare, type LodUnit, packLodOverlap } from '@molstar/graphics/gl/lod-range';
import type { DrawIndirect } from '@molstar/graphics/gl/compute';
import { hasItemClasses } from '@molstar/graphics/gl/compute/cell-cull';
import { StoreClasses } from '@molstar/graphics/gl/compute/paged-stages';
import { AutoGpuCullingMinRasterSpheres } from '@molstar/graphics/gl/renderable/merged';
import { LocationIterator } from '../util/location-iterator.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type TransformData, createIdentityTransform } from './transform-data.js';
import type { Theme } from '@molstar/graphics/theme/theme';
import { ColorNames } from '@molstar/core/util/color/names';
import { NullLocation } from '@molstar/model/model/location';
import { UniformColorTheme } from '@molstar/graphics/theme/color/uniform';
import { UniformSizeTheme } from '@molstar/graphics/theme/size/uniform';
import { smoothstep } from '@molstar/core/math/interpolate';
import { Material } from '@molstar/core/util/material';
import { Clip } from '@molstar/core/util/clip';
import { Vec2 } from '@molstar/core/math/linear-algebra/3d/vec2';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';
import type { InteriorProps } from './interior.js';

export const VisualQualityInfo = {
  custom: {},
  auto: {},
  highest: {},
  higher: {},
  high: {},
  medium: {},
  low: {},
  lower: {},
  lowest: {},
};
export type VisualQuality = keyof typeof VisualQualityInfo;
export const VisualQualityNames = Object.keys(VisualQualityInfo) as VisualQuality[];
export const VisualQualityOptions = PD.arrayToOptions(VisualQualityNames);

//

export const ColorSmoothingParams = {
  smoothColors: PD.MappedStatic('auto', {
    auto: PD.Group({}),
    on: PD.Group({
      resolutionFactor: PD.Numeric(2, { min: 0.5, max: 6, step: 0.1 }),
      sampleStride: PD.Numeric(3, { min: 1, max: 12, step: 1 }),
    }),
    off: PD.Group({}),
  }),
};
export type ColorSmoothingParams = typeof ColorSmoothingParams;

export function hasColorSmoothingProp(props: PD.Values<any>): props is PD.Values<ColorSmoothingParams> {
  return !!props.smoothColors;
}

export function getColorSmoothingProps(
  smoothColors: PD.Values<ColorSmoothingParams>['smoothColors'],
  preferSmoothing?: boolean,
  resolution?: number,
) {
  if (
    (smoothColors.name === 'on' || (smoothColors.name === 'auto' && preferSmoothing)) &&
    resolution &&
    resolution < 3
  ) {
    // on WebGPU the vertices of a surface are in another order every run: so are the sampled ones, and the colors differ
    // a little (graphics spec, geometry.md §7)
    let stride = 3;
    if (smoothColors.name === 'on') {
      resolution *= smoothColors.params.resolutionFactor;
      stride = smoothColors.params.sampleStride;
    } else {
      // https://graphtoy.com/?f1(x,t)=(2-smoothstep(0,1.1,x))*x&coords=0.7,0.6,1.8
      resolution *= 2 - smoothstep(0, 1.1, resolution);
      resolution = Math.max(0.5, resolution);
      if (resolution > 1.2) stride = 2;
    }
    return { resolution, stride };
  }
}

//

export type InstanceGranularityValue = true | false | 'auto';
export const InstanceGranularityOptions: [InstanceGranularityValue, string][] = [
  [true, 'On'],
  [false, 'Off'],
  ['auto', 'Auto'],
];

/**
 * Threshold (in `groupCount * instanceCount`, e.g. number of marker-texture
 * slots) above which `instanceGranularity: 'auto'` resolves to `true`.
 */
export const AutoInstanceGranularityThreshold = 50_000_000;

/**
 * Resolves the `instanceGranularity` param value to a boolean.
 */
export function resolveInstanceGranularity(
  value: InstanceGranularityValue,
  groupCount: number,
  instanceCount: number,
): boolean {
  if (value === 'auto') return groupCount * instanceCount > AutoInstanceGranularityThreshold;
  return value;
}

//

export type GpuCullingValue = true | false | 'auto';
export const GpuCullingOptions: [GpuCullingValue, string][] = [
  [true, 'On'],
  [false, 'Off'],
  ['auto', 'Auto'],
];

/**
 * Instances per draw (`getCulledDrawCount`) from which `gpuCulling: 'auto'` culls on the GPU: it replays its
 * draws every frame (about 0.28 µs each), the CPU culling costs about 10 ns per instance in frames whose
 * view changed
 */
export const AutoGpuCullingThreshold = 30;

/**
 * Instances from which `gpuCulling: 'auto'` culls on the GPU: a GPU-culled object costs about 0.1-0.3 ms per frame of
 * its own (its dispatches, the Hi-Z levels it asks for, its draws), the CPU's 10 ns per instance in
 * frames whose view changed. 100 chains as spacefill rotating, CPU / GPU: 30k instances 0.52 / 0.78 ms, 50k 0.75 /
 * 0.75, 100k 1.40 / 0.84; as cartoon the CPU ahead up to 100k (1.25 / 1.32) (`merging/instances-*`)
 */
export const AutoGpuCullingMinInstances = 50000;

// defined with the renderer's culling of merged objects, which reads it too (`gl/renderable/merged.ts`)
export { AutoGpuCullingMinRasterSpheres };

/**
 * The draws a frame of `objects` of `type` merged and culled on the GPU, of `levels` each (`resolveGpuCulling`): a
 * segment and level's, or a level and class's where its items are drawn by class (spheres, points, cylinders and tubes,
 * `hasItemClasses`), so no more with more objects. 3,216 targets' cartoon of 196k copies by class, whole view: 14.3 ms
 * culled on the CPU, 4.7 on the GPU
 */
export function getCulledDrawCount(type: string, objects: number, levels: number) {
  return Math.max(1, levels) * (hasItemClasses(type, objects) ? Math.min(objects, StoreClasses) : objects);
}

/**
 * Resolves the `gpuCulling` param value for `instanceCount` instances drawn by `drawCount` draws (`getCulledDrawCount`);
 * `rasterSpheres`: the spheres of those instances the sphere raster could draw, 0 where the device has no raster
 */
export function resolveGpuCulling(
  value: GpuCullingValue,
  instanceCount: number,
  drawCount: number,
  rasterSpheres = 0,
): boolean {
  if (value === 'auto') {
    if (rasterSpheres >= AutoGpuCullingMinRasterSpheres) return true;
    return instanceCount >= Math.max(AutoGpuCullingMinInstances, AutoGpuCullingThreshold * Math.max(1, drawCount));
  }
  return value;
}

//

export namespace BaseGeometry {
  /** Whether objects fade at their lod distances (`dLodFade`): `lod` with a min or max distance */
  export function hasLodFade(lod: Vec3): boolean {
    return lod[0] !== 0 || lod[1] !== 0;
  }

  /**
   * Whether objects fade at their lod distances by each instance's distance (`dLodFadeInstance`), not each fragment's:
   * a band (`hasLodFade`) and `lodFadeBy` 'instance', what a particle target's props carry (no other geometry's). Why:
   * two objects drawing an instance at different depths (a cartoon inside its surface) hand over by one distance
   */
  export function hasLodFadeInstance(props: { readonly lod: Vec3; readonly lodFadeBy?: string }): boolean {
    return hasLodFade(props.lod) && props.lodFadeBy === 'instance';
  }

  /** What `lod` counts in (`LodUnit`): distances (Å) but where a particle target's props say (no other geometry's) */
  export function getLodUnit(props: { readonly lodUnit?: LodUnit }): LodUnit {
    return props.lodUnit ?? 'distance';
  }

  /** `uLod` (`packLodOverlap`) and `uLodRange` (the overlap as it is, w 1 by size on screen) of `props` */
  function setLodRange(uLod: Vec4, uLodRange: Vec4, props: { readonly lod: Vec3; readonly lodUnit?: LodUnit }) {
    const { lod } = props;
    const unit = getLodUnit(props);
    const max = getLodMax(lod);
    Vec4.set(uLod, lod[0], max, packLodOverlap(lod[2], hasLodFade(lod) ? unit : 'distance'), 0);
    if (unit === 'screen') Vec4.set(uLodRange, lod[0], max, getLodShare(lod[2]), 1);
    else Vec4.set(uLodRange, lod[0], max, lod[2], 0);
  }

  /** the max of a range with a min and no max (`lod`'s max 0 or below): beyond any scene, finite in a shader's f32 */
  export const UnboundedLodMax = 1e30;

  /**
   * The max distance `uLod` and `uLodRange` hold for `lod`: its own, `UnboundedLodMax` where it has a min and no max (0
   * or below). Why: the culls (the CPU's, the cell cull, the sphere raster's) test a sphere past the max as out, a max of
   * 0 too, where the fragment's fade (`fadeLod`) read it as none: a band with no max drew nothing
   */
  export function getLodMax(lod: Vec3): number {
    return lod[1] > 0 || lod[0] === 0 ? lod[1] : UnboundedLodMax;
  }

  /**
   * Whether bumps show by the props (`dBump`): frequency, amplitude and bumpiness above 0, the bumpiness of the material
   * or of the interior's substance; a substance layer (`dSubstance`) can add bumpiness per group as well
   */
  export function hasBump(props: {
    bumpFrequency: number;
    bumpAmplitude: number;
    material: Material;
    interior: InteriorProps;
  }): boolean {
    if (!(props.bumpFrequency > 0 && props.bumpAmplitude > 0)) return false;
    const { substance, substanceStrength } = props.interior;
    return props.material.bumpiness > 0 || (substance.bumpiness > 0 && substanceStrength > 0);
  }

  export const MaterialCategory: PD.Info = { category: 'Material' };
  export const ShadingCategory: PD.Info = { category: 'Shading' };
  export const CullingLodCategory: PD.Info = { category: 'Culling & LOD' };
  export const CustomQualityParamInfo: PD.Info = {
    category: 'Custom Quality',
    hideIf: (params: PD.Values<Params>) => typeof params.quality !== 'undefined' && params.quality !== 'custom',
  };

  export const Params = {
    alpha: PD.Numeric(
      1,
      { min: 0, max: 1, step: 0.01 },
      { label: 'Opacity', isEssential: true, description: 'How opaque/transparent the representation is rendered.' },
    ),
    quality: PD.Select<VisualQuality>('auto', VisualQualityOptions, {
      isEssential: true,
      description: 'Visual/rendering quality of the representation.',
    }),
    material: Material.getParam(),
    clip: PD.Group(Clip.Params),
    clipGhost: PD.Boolean(true, {
      description: 'What the clip objects remove drawn as a ghost, where the canvas draws ghosts (`clipGhost`).',
    }),
    emissive: PD.Numeric(0, { min: 0, max: 1, step: 0.01 }),
    density: PD.Numeric(
      0.2,
      { min: 0, max: 1, step: 0.01 },
      { description: 'Density value to estimate object thickness.' },
    ),
    instanceGranularity: PD.Select<InstanceGranularityValue>('auto', InstanceGranularityOptions, {
      description:
        'Use instance granularity for marker, transparency, clipping, overpaint, substance data to save memory. When set to `auto`, granularity is enabled if `groupCount * instanceCount` exceeds `AutoInstanceGranularityThreshold`.',
    }),
    gpuCulling: PD.Select<GpuCullingValue>('auto', GpuCullingOptions, {
      ...CullingLodCategory,
      description:
        "Cull and choose the level of detail per cell of instances on the GPU where the device supports it (WebGPU with compute and indirect draws by first instance), merging the render objects for it. When set to `auto`, enabled with many instances (`AutoGpuCullingMinInstances`), and many per draw (`AutoGpuCullingThreshold`), or with many spheres where the device has the sphere raster, which takes such objects only (`AutoGpuCullingMinRasterSpheres`): those culled on the GPU only where the raster takes them (the renderer's `sphereRaster` and `sphereRasterObjects`), else on the CPU. A particle list's cartoons (as tubes), GPU surfaces and sticks at any count.",
    }),
    lod: PD.Vec3(Vec3(), undefined, {
      ...CullingLodCategory,
      description:
        "The range the whole representation is drawn in: from the min to the max distance from the camera plane, in Å, faded over the overlap at both ends (a particle target's by its `lodUnit`). A max of 0: no max. All 0: at any distance. Not its levels of detail by size on screen.",
      fieldLabels: { x: 'Min Distance', y: 'Max Distance', z: 'Overlap (Shader)' },
    }),
    cellSize: PD.Numeric(
      200,
      { min: 0, max: 5000, step: 100 },
      { ...CullingLodCategory, description: 'Instance grid cell size.' },
    ),
    batchSize: PD.Numeric(
      2000,
      { min: 0, max: 50000, step: 500 },
      { ...CullingLodCategory, description: 'Instance grid batch size.' },
    ),
  };
  export type Params = typeof Params;

  export type Counts = { drawCount: number; vertexCount: number; groupCount: number; instanceCount: number };

  export function createSimple(colorValue = ColorNames.grey, sizeValue = 1, transform?: TransformData) {
    if (!transform) transform = createIdentityTransform();
    const locationIterator = LocationIterator(
      1,
      transform.instanceCount.ref.value,
      1,
      () => NullLocation,
      false,
      () => false,
    );
    const theme: Theme = {
      color: UniformColorTheme({}, { value: colorValue, lightness: 0, saturation: 0 }),
      size: UniformSizeTheme({}, { value: sizeValue }),
    };
    return { transform, locationIterator, theme };
  }

  export function createValues(props: PD.Values<Params>, counts: Counts) {
    return { ...createPropValues(props), ...createCountValues(props, counts) };
  }

  /** The cells of `createValues` from the props alone: the same for every member of a merged visual of these props */
  export function createPropValues(props: PD.Values<Params>) {
    const uLod = Vec4();
    const uLodRange = Vec4();
    setLodRange(uLod, uLodRange, props);
    const clip = getSharedClip(props.clip);
    return {
      alpha: ValueCell.create(props.alpha),
      uAlpha: ValueCell.create(clamp(props.alpha, 0, 1)),
      // set by the canvas from the representation's state (`occludedAlpha`, `pickAtAnyAlpha`)
      uPickingAlphaMin: ValueCell.create(0),
      // set by the canvas for its overlay layer
      dOverlay: ValueCell.create(false),
      uOccludedAlpha: ValueCell.create(1),
      // filled by the render item when used, see `BaseSchema.aVertex`
      aVertex: ValueCell.create(new Float32Array(0)),
      uMetalness: ValueCell.create(props.material.metalness),
      uRoughness: ValueCell.create(props.material.roughness),
      uBumpiness: ValueCell.create(props.material.bumpiness),
      uEmissive: ValueCell.create(props.emissive),
      uDensity: ValueCell.create(props.density),

      dClipObjects: ValueCell.create(clip.objects.count > 0),
      dClipObjectCount: ValueCell.create(clip.objects.count),
      uClipObjectCount: ValueCell.create(clip.objects.count),
      dClipVariant: ValueCell.create(clip.variant),
      clipObjects: ValueCell.create(clip.objects),
      uClipObjectFrame: ValueCell.create(clip.objects.frame),
      uClipObjectShape: ValueCell.create(clip.objects.shape),
      clipGhost: ValueCell.create(props.clipGhost),

      uLod: ValueCell.create(uLod),
      uLodRange: ValueCell.create(uLodRange),
      uLodIndex: ValueCell.create(-1),
      uLodStride: ValueCell.create(1),
      uLodOffset: ValueCell.create(0),
      // a level draw's band mode and fadeBy (`LodFadeModes`, `LodFadeBys`), set per level by the renderable
      uLodFade: ValueCell.create(Vec2()),
      dLodFade: ValueCell.create(hasLodFade(props.lod)),
      dLodFadeInstance: ValueCell.create(hasLodFadeInstance(props)),
    };
  }

  /** The cells of `createValues` from a geometry's counts (`uInstanceGranularity` by its props too) */
  export function createCountValues(props: PD.Values<Params>, counts: Counts) {
    return {
      uVertexCount: ValueCell.create(counts.vertexCount),
      uGroupCount: ValueCell.create(counts.groupCount),
      drawCount: ValueCell.create(counts.drawCount),
      drawIndirect: ValueCell.create<DrawIndirect | undefined>(undefined),
      uInstanceGranularity: ValueCell.create(
        resolveInstanceGranularity(props.instanceGranularity, counts.groupCount, counts.instanceCount),
      ),
    };
  }

  /**
   * The clip props each values' clip cells were updated with last (`updateValues`), by their `clipObjects` cell: values
   * that share the cells (a merged visual's records and their part's shared values) share the entry, so a write through
   * either is seen by both
   */
  const clipProps = new WeakMap<object, Clip.Props>();
  /**
   * The clip of a clip props object, made once: the visuals of a representation share their props' clip (each target of
   * a particle list, each unit), so a moved clip object is computed once, not per visual. Read only.
   */
  const clips = new WeakMap<Clip.Props, Clip>();
  function getSharedClip(props: Clip.Props) {
    let clip = clips.get(props);
    if (!clip) {
      clip = Clip.getClip(props);
      clips.set(props, clip);
    }
    return clip;
  }

  /** Whether `a` and `b` set the same clip defines (`dClipObjects`, `dClipObjectCount`, `dClipVariant`) */
  export function isSameClipDefines(a: Clip.Props, b: Clip.Props) {
    const count = (p: Clip.Props) => Math.min(p.objects.length, Clip.MaxObjectCount);
    return a.variant === b.variant && count(a) === count(b);
  }

  /**
   * Whether `props` differ from `before` by their clip alone (a clip object moved, a clipping gizmo's drag): the other
   * props compared by reference, as the representations keep a prop's value while it is unchanged
   */
  export function isClipChangeOnly(props: { readonly clip: Clip.Props }, before: { readonly clip: Clip.Props }) {
    if (props === before || props.clip === before.clip) return false;
    const p = props as { readonly [k: string]: unknown };
    const b = before as { readonly [k: string]: unknown };
    for (const k in p) if (k !== 'clip' && p[k] !== b[k]) return false;
    for (const k in b) if (!(k in p)) return false;
    return true;
  }

  /** The clip values of `values` for `clip` (as `updateValues` sets them), nothing else */
  /**
   * `clip` into `values`, not again where it is what they were updated with last; `force`: whatever they were (their
   * cells written by another, e.g. `createEmptyMergeMember` copying a member's)
   */
  export function updateClip(values: BaseValues, clip: Clip.Props, force = false) {
    if (!force && clipProps.get(values.clipObjects) === clip) return;
    clipProps.set(values.clipObjects, clip);
    const c = getSharedClip(clip);
    ValueCell.updateIfChanged(values.dClipObjects, c.objects.count > 0);
    ValueCell.updateIfChanged(values.dClipObjectCount, c.objects.count);
    ValueCell.updateIfChanged(values.uClipObjectCount, c.objects.count);
    ValueCell.updateIfChanged(values.dClipVariant, c.variant);
    ValueCell.update(values.clipObjects, c.objects);
    ValueCell.update(values.uClipObjectFrame, c.objects.frame);
    ValueCell.update(values.uClipObjectShape, c.objects.shape);
  }

  export function updateValues(values: BaseValues, props: PD.Values<Params>) {
    ValueCell.updateIfChanged(values.alpha, props.alpha);
    ValueCell.updateIfChanged(values.uAlpha, clamp(props.alpha, 0, 1));
    ValueCell.updateIfChanged(values.uMetalness, props.material.metalness);
    ValueCell.updateIfChanged(values.uRoughness, props.material.roughness);
    ValueCell.updateIfChanged(values.uBumpiness, props.material.bumpiness);
    ValueCell.updateIfChanged(values.uEmissive, props.emissive);
    ValueCell.updateIfChanged(values.uDensity, props.density);
    ValueCell.updateIfChanged(values.clipGhost, props.clipGhost);

    // the clip of the props applied last: updates keep the props' clip unless it changed (e.g. a recolor of many units)
    updateClip(values, props.clip);

    ValueCell.updateIfChanged(
      values.uInstanceGranularity,
      resolveInstanceGranularity(
        props.instanceGranularity,
        values.uGroupCount.ref.value,
        values.instanceCount.ref.value,
      ),
    );
    setLodRange(values.uLod.ref.value, values.uLodRange.ref.value, props);
    ValueCell.update(values.uLod, values.uLod.ref.value);
    ValueCell.update(values.uLodRange, values.uLodRange.ref.value);
    ValueCell.updateIfChanged(values.dLodFade, hasLodFade(props.lod));
    ValueCell.updateIfChanged(values.dLodFadeInstance, hasLodFadeInstance(props));
  }

  export function createRenderableState(props: Partial<PD.Values<Params>> = {}): RenderableState {
    const opaque = props.alpha === undefined ? true : props.alpha === 1;
    return RenderableState.create({
      disposed: false,
      visible: true,
      pickable: true,
      colorOnly: false,
      opaque,
      writeDepth: opaque,
    });
  }

  export function updateRenderableState(state: RenderableState, props: PD.Values<Params>) {
    state.opaque = props.alpha >= 1;
    state.writeDepth = state.opaque;
  }
}
