/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { SiteColorParams } from './site-color.js';
import { VolumeIsosurfaceParams } from '../../../volume/isosurface.js';
import { BlobSurfaceCoreParams } from '../../../structure/visual/util/blob-surface.js';
import { MolecularSurfaceCalculationParams } from '@molstar/core/math/geometry/molecular-surface';
import { getElementCountQuality, getQualityProps } from '../../../util.js';

// A particle target representation's params, by target kind and geometry type, and the props of a target.

/** Removes the params every target kind shares (see `ParticleTargetCommonParams`). */
function withoutCommon<P extends PD.Params>(params: P): P {
  const out: PD.Params = { ...params };
  for (const k of Object.keys(ParticleTargetCommonParams)) delete out[k];
  return out as P;
}

/** Copies `params`, hiding each of them unless the group's `type` is `type` (one of them). */
function forType<P extends PD.Params>(type: string | readonly string[], params: P): P {
  const types = typeof type === 'string' ? [type] : type;
  const out: PD.Params = {};
  for (const k of Object.keys(params)) {
    const hideIf = params[k].hideIf;
    out[k] = { ...params[k], hideIf: (p: { type: string }) => !types.includes(p.type) || !!hideIf?.(p) };
  }
  return out as P;
}

// Quality is resolved per target (see `createParticleTargetPropsProvider`) and is therefore
// part of the per-kind groups, where it also drives the hiding of custom quality params.
const { quality, ...BaseParams } = BaseGeometry.Params;

/** Params shared by all target kinds; the per-kind groups below are merged on top of these. */
export const ParticleTargetCommonParams = {
  ...BaseParams,
  instanceGranularity: PD.Boolean(true, { isHidden: true }), // groupCount is always 1, so granularity is moot
  lodPixelSize: Spheres.getLodPixelSizeParam(Spheres.LodPixelPresets.quality),
};
export type ParticleTargetCommonParams = typeof ParticleTargetCommonParams;

/**
 * Params for targets that are structures, rendered as sphere impostors, a sphere mesh, a blob, Gaussian or molecular
 * surface, or a cartoon.
 */
export const ParticleTargetStructureParams = {
  ...withoutCommon(Spheres.Params),
  ...withoutCommon(Mesh.Params),
  solidInterior: PD.Boolean(true, BaseGeometry.ShadingCategory),
  type: PD.Select<string>(
    'spacefill',
    PD.arrayToOptions(['spacefill', 'blob-surface', 'gaussian-surface', 'molecular-surface', 'cartoon']),
    {
      isEssential: true,
      description: 'How the elements of the target are rendered.',
    },
  ),
  ...forType('spacefill', {
    sizeFactor: PD.Numeric(1, { min: 0.01, max: 10, step: 0.01 }),
    detail: PD.Numeric(0, { min: 0, max: 3, step: 1 }, BaseGeometry.CustomQualityParamInfo),
    tryUseImpostor: PD.Boolean(true),
    // targets of sites and structures: their atoms by element near the camera
    ...SiteColorParams,
  }),
  ...forType('blob-surface', {
    blobSize: BlobSurfaceCoreParams.blobSize,
    blobMethod: BlobSurfaceCoreParams.blobMethod,
    adjustResolution: BlobSurfaceCoreParams.adjustResolution,
    blobShape: BlobSurfaceCoreParams.blobShape,
  }),
  // the surfaces' own (a blob surface's and a Gaussian surface's alike, defaults too)
  ...forType(['blob-surface', 'gaussian-surface', 'molecular-surface'], {
    resolution: BlobSurfaceCoreParams.resolution,
  }),
  ...forType('molecular-surface', {
    probeRadius: MolecularSurfaceCalculationParams.probeRadius,
  }),
  ...forType(['blob-surface', 'gaussian-surface'], {
    radiusOffset: BlobSurfaceCoreParams.radiusOffset,
    smoothness: BlobSurfaceCoreParams.smoothness,
  }),
  ...forType(['blob-surface', 'gaussian-surface', 'molecular-surface', 'cartoon'], {
    lodTolerance: PD.Numeric(
      4,
      { min: 0, max: 8, step: 0.5 },
      {
        description:
          "Levels of detail: a target's surface at coarser grids too, an instance drawn at the one that is off the finest by at most this many pixels at its distance. 0: one grid for all.",
      },
    ),
  }),
  ...forType(['gaussian-surface', 'molecular-surface'], {
    tryUseGpu: PD.Boolean(true, {
      description:
        "Make the surface on the GPU where it can (WebGPU). Experimental. With levels of detail a coarse grid for every target and finer ones for the targets a view is near, made as it draws them (to 2 Å with the quality by size, else to the quality's grid, 1 Å at the finest); without, every target at its own grid.",
    }),
  }),
  // a type's own memory of its levels of detail (`getTargetLodMemory`: what a target's props name `lodMemory`)
  ...forType('gaussian-surface', {
    gaussianLodMemory: PD.Numeric(
      256,
      { min: 0, max: 4096, step: 32 },
      {
        description:
          'With levels of detail of a Gaussian surface made on the GPU: the MiB of the finer levels kept; over them the ones no view drew lately are let go. 0: all kept.',
        hideIf: (p: { lodTolerance: number; tryUseGpu: boolean }) => !p.lodTolerance || !p.tryUseGpu,
      },
    ),
  }),
  ...forType('molecular-surface', {
    molecularLodMemory: PD.Numeric(
      256,
      { min: 0, max: 4096, step: 32 },
      {
        description:
          'With levels of detail of a molecular surface made on the GPU: the MiB of the finer levels kept; over them the ones no view drew lately are let go. 0: all kept.',
        hideIf: (p: { lodTolerance: number; tryUseGpu: boolean }) => !p.lodTolerance || !p.tryUseGpu,
      },
    ),
  }),
  ...forType('cartoon', {
    cartoonLodMemory: PD.Numeric(
      32,
      { min: 0, max: 4096, step: 8 },
      {
        description:
          'Of a cartoon drawn from control points: the MiB the shared indices of a grid may be; a target of more points is drawn from a coarser grid on. 0: no limit.',
      },
    ),
  }),
};
export type ParticleTargetStructureParams = typeof ParticleTargetStructureParams;

/**
 * The memory (MiB) of the levels of detail of a structure target of `props`' type: its type's own param
 * (`gaussianLodMemory`, `molecularLodMemory`, `cartoonLodMemory`); 0 for a type without
 */
export function getTargetLodMemory(props: {
  type: string;
  gaussianLodMemory?: number;
  molecularLodMemory?: number;
  cartoonLodMemory?: number;
}) {
  if (props.type === 'gaussian-surface') return props.gaussianLodMemory ?? 0;
  if (props.type === 'molecular-surface') return props.molecularLodMemory ?? 0;
  if (props.type === 'cartoon') return props.cartoonLodMemory ?? 0;
  return 0;
}

/** Params for targets that are shapes, rendered using the shape's own geometry. */
export const ParticleTargetShapeParams = {
  scaleByRadius: PD.Boolean(true, {
    description: 'Scale each instance of the shape by the radius of the particle it is placed at.',
  }),
  ...withoutCommon(Mesh.Params),
};
export type ParticleTargetShapeParams = typeof ParticleTargetShapeParams;

/** Params for targets that are volumes, rendered as an isosurface mesh or as dots. */
export const ParticleTargetVolumeParams = {
  ...withoutCommon(Spheres.Params),
  ...withoutCommon(Mesh.Params),
  solidInterior: PD.Boolean(true, BaseGeometry.ShadingCategory),
  type: PD.Select<string>('isosurface', PD.arrayToOptions(['isosurface', 'dot']), {
    isEssential: true,
    description: 'How the volume of the target is rendered.',
  }),
  isoValue: VolumeIsosurfaceParams.isoValue,
  ...forType('isosurface', {
    wrap: VolumeIsosurfaceParams.wrap,
    floodfill: VolumeIsosurfaceParams.floodfill,
  }),
  ...forType('dot', {
    perturbPositions: PD.Boolean(false),
    sizeFactor: PD.Numeric(
      1,
      { min: 0, max: 10, step: 0.1 },
      {
        description: 'Radius of a dot. Dots are sized uniformly, the representation size theme does not apply to them.',
      },
    ),
    detail: PD.Numeric(0, { min: 0, max: 3, step: 1 }, BaseGeometry.CustomQualityParamInfo),
    tryUseImpostor: PD.Boolean(true),
  }),
  scaleByRadius: PD.Boolean(false, {
    description: 'Scale each instance of the volume geometry by the radius of the particle it is placed at.',
  }),
  // dots: levels by size on screen for the dots' own size
  lodRadius: Spheres.getLodRadiusParam(0),
};
export type ParticleTargetVolumeParams = typeof ParticleTargetVolumeParams;

export const ParticleTargetRepresentationParams = {
  ...ParticleTargetCommonParams,
  occluder: PD.Select<'auto' | 'compute' | 'off'>(
    'auto',
    [
      ['auto', 'Given'],
      ['compute', 'Computed where none'],
      ['off', 'Off'],
    ],
    {
      label: 'Occluder Grid',
      description:
        "What the particles hide as optical densities on a grid (the GPU's occlusion primed from it: what lies behind dense content culled through the gaps between molecules). Given: a pack's or its tiles'; computed where none: once a list as it is drawn whole (about a second for 30 million particles); off: none. With clip objects, what they remove hides nothing; none while the object is moved.",
      isEssential: false,
    },
  ),
  maxParticles: PD.Numeric(
    0,
    { min: 0, max: 50_000_000, step: 100_000 },
    {
      label: 'Max Particles',
      description:
        "The copies' particles drawn at most (0: no cap), WebGPU: the copies of a list with templates drawn a level coarser while a frame needs more, finer again where it fits; their pages read only where drawn at full detail. What bounds a view's reads and draws whatever its distance.",
      isEssential: false,
    },
  ),
  structure: PD.Group(ParticleTargetStructureParams, {
    isExpanded: false,
    description: 'Parameters applied to targets that are structures.',
  }),
  shape: PD.Group(ParticleTargetShapeParams, {
    isExpanded: false,
    description: 'Parameters applied to targets that are shapes.',
  }),
  volume: PD.Group(ParticleTargetVolumeParams, {
    isExpanded: false,
    description: 'Parameters applied to targets that are volumes.',
  }),
};
export type ParticleTargetRepresentationParams = typeof ParticleTargetRepresentationParams;
export type ParticleTargetRepresentationProps = PD.Values<ParticleTargetRepresentationParams>;

/**
 * The flat props used for a single target: the common props with the group of the target's
 * kind merged on top. Only the params of the matching kind are present, so kind-specific
 * props are optional here.
 */
export type ParticleTargetProps = PD.Values<ParticleTargetCommonParams> &
  Partial<PD.Values<ParticleTargetStructureParams>> &
  Partial<PD.Values<ParticleTargetShapeParams>> &
  Partial<PD.Values<ParticleTargetVolumeParams>>;

/** Resolves the flat props for a single target, see `createParticleTargetPropsProvider`. */
export type ParticleTargetPropsProvider = (target: ParticleTarget) => ParticleTargetProps;

/**
 * Create a provider that flattens the representation props for a single target: common props
 * with the group for the target's kind merged on top, with quality-derived props resolved
 * against the target's own data (e.g. sphere detail from the number of spheres).
 *
 * The per-kind flattening is done once up front and the quality resolution is memoized per
 * target data object, since targets are commonly shared between many particles and the work
 * would otherwise be repeated for every target on every update.
 *
 * Create one provider per update; it holds the props by value.
 */
export function createParticleTargetPropsProvider(
  props: ParticleTargetRepresentationProps,
): ParticleTargetPropsProvider {
  const { structure, shape, volume, ...common } = props;
  const bases = {
    // `lodMemory`: its type's own (`getTargetLodMemory`), what the types' geometries read
    structure: { ...common, ...structure, lodMemory: getTargetLodMemory(structure) } as ParticleTargetProps,
    // sites drawn as a structure's elements are
    sites: { ...common, ...structure, lodMemory: getTargetLodMemory(structure) } as ParticleTargetProps,
    shape: { ...common, ...shape } as ParticleTargetProps,
    volume: { ...common, ...volume } as ParticleTargetProps,
    // a template's: never drawn as one (its leaves are, `templateNotDrawn`), keyed alike
    particles: common as ParticleTargetProps,
  };
  const cache = new Map<unknown, ParticleTargetProps>();
  // the targets' props of one kind and quality one object (thousands of targets, a few qualities): what is keyed by
  // them sees the few (`computeParticleTargetSignatures`)
  const interned = new Map<string, ParticleTargetProps>();

  return (target) => {
    const data = ParticleTarget.data(target);
    let resolved = cache.get(data);
    if (!resolved) {
      const flat = bases[target.kind];
      // sites' auto quality by their count, as a structure's by its elements
      const quality =
        target.kind === 'sites' && flat.quality === 'auto'
          ? { ...flat, quality: getElementCountQuality(target.sites.count) }
          : flat;
      const qualityProps = getQualityProps(quality, data);
      const key = `${target.kind}|${JSON.stringify(qualityProps)}`;
      resolved = interned.get(key);
      if (!resolved) {
        resolved = { ...flat, ...qualityProps };
        interned.set(key, resolved);
      }
      cache.set(data, resolved);
    }
    return resolved;
  };
}
