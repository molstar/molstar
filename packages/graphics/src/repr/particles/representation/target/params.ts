/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { FarOctahedronPixels } from './surface-levels.js';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParticleTarget } from '@molstar/model/model/particles/particle-list';
import { LodBallsGrowth, LodBallsUntil } from '@molstar/graphics/geo/geometry/lod-levels';
import { Cylinders } from '@molstar/graphics/geo/geometry/cylinders/cylinders';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshLodFade } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { LodUnit } from '@molstar/graphics/gl/lod-range';
import { type LodFadeBy, LodFadeBys } from '@molstar/graphics/gl/lod-pixels';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { ColorLevelsParams } from './color-levels.js';
import { isListColoring } from './list-levels.js';
import { SiteColorParams } from './site-color.js';
import { hasTargetAtoms, hasTargetTrace } from './target-parts.js';
import { VolumeIsosurfaceParams } from '../../../volume/isosurface.js';
import { BlobSurfaceCoreParams } from '../../../structure/visual/util/blob-surface.js';
import { MolecularSurfaceCalculationParams } from '@molstar/core/math/geometry/molecular-surface';
import { getElementCountQuality, getQualityProps } from '../../../util.js';
import type { VisualQuality } from '@molstar/graphics/geo/geometry/base';
import { getSurfaceTargetGpuFirst, type SurfaceTargetGpuLevelProps } from './surface-gpu-levels.js';
import { VolumeTargetSlots } from './volume.js';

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

/**
 * Where a fade's share is taken, of its levels' bands and of its distance range (`lod`) alike: by each copy's
 * distance (`instance`, the visuals of a copy handing over together), or by each fragment's
 */
const LodFadeByParam = PD.Select<LodFadeBy>('instance', PD.arrayToOptions(LodFadeBys), {
  description:
    "Where a fade's share is taken, at the distance range's ends and between levels of detail: by the copy (a copy changing as a whole, every representation of it alike), or by each fragment's distance (the change sweeping through a large copy).",
});

/** What the range (`lod`) counts in, each representation its own: layers of one hand-over by the same (`VisualBands`) */
const LodUnitParam = PD.Select<LodUnit>(
  'distance',
  [
    ['distance', 'Distance (Å)'],
    ['screen', 'Size on screen (Å a pixel)'],
  ],
  {
    description:
      "What the distance range (`lod`) counts in: Å from the camera plane, or the Å a CSS pixel of the canvas covers there, its overlap then a share of each hand-over's boundary. By size on screen a hand-over follows the field of view and the canvas's height; an orthographic view's is that of the perspective view of its camera.",
  },
);

/** Params shared by all target kinds; the per-kind groups below are merged on top of these. */
export const ParticleTargetCommonParams = {
  ...BaseParams,
  instanceGranularity: PD.Boolean(true, { isHidden: true }), // groupCount is always 1, so granularity is moot
  density: PD.Numeric(
    0.5,
    { min: 0, max: 1, step: 0.01 },
    {
      description:
        'How solid the targets are, to estimate how far back they reach in illumination: of a cartoon and of balls and sticks a fifth of it, they are mostly gaps.',
    },
  ),
  lodPixelSize: Spheres.getLodPixelSizeParam(Spheres.LodPixelPresets.quality),
  lodFadeBy: LodFadeByParam,
  lodUnit: LodUnitParam,
};
export type ParticleTargetCommonParams = typeof ParticleTargetCommonParams;

/** The levels of detail of a target's surface: a structure's, a volume's isosurface */
const SurfaceLevelParams = {
  lodTolerance: PD.Numeric(
    4,
    { min: 0, max: 8, step: 0.5 },
    {
      description:
        "Levels of detail: a target's surface at coarser grids too, an instance drawn at the one that is off the finest by at most this many pixels at its distance. 0: one grid for all.",
    },
  ),
  lodFarPixels: PD.Numeric(
    FarOctahedronPixels,
    { min: 1, max: 64, step: 1 },
    {
      description:
        "Levels of detail: the pixels a target's bounding radius covers where it is drawn as one octahedron; nearer, its surface is made, or its cartoon drawn.",
      hideIf: (p: { lodTolerance: number }) => !p.lodTolerance,
    },
  ),
  lodFade: PD.Numeric(
    MeshLodFade,
    { min: 0, max: 0.5, step: 0.01 },
    {
      description:
        "Levels of detail: the share of a level's start before it over which an instance is drawn at both levels, each fragment by one (a dither). 0: levels switch.",
      hideIf: (p: { lodTolerance: number }) => !p.lodTolerance,
    },
  ),
  lodNearMemory: PD.Numeric(
    256,
    { min: 0, max: 4096, step: 32 },
    {
      description:
        "With levels of detail of a surface made on the CPU, or of a cartoon drawn as a mesh (without WebGPU): the MiB of the targets' surfaces made for near copies, with those copies, kept; over them the ones no view drew near lately are let go, a surface's octahedron or a cartoon's coarsest mesh standing in again. 0: all kept.",
      hideIf: (p: { lodTolerance: number }) => !p.lodTolerance,
    },
  ),
};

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
    PD.arrayToOptions([
      'spacefill',
      'ball-and-stick',
      'blob-surface',
      'gaussian-surface',
      'molecular-surface',
      'cartoon',
    ]),
    {
      isEssential: true,
      description: 'How the elements of the target are rendered.',
    },
  ),
  ...forType(
    ['spacefill', 'ball-and-stick', 'blob-surface', 'gaussian-surface', 'molecular-surface', 'cartoon'],
    ColorLevelsParams,
  ),
  ...forType('spacefill', {
    sizeFactor: PD.Numeric(1, { min: 0.01, max: 10, step: 0.01 }),
  }),
  ...forType('ball-and-stick', {
    ballSize: PD.Numeric(
      0.15,
      { min: 0.01, max: 1, step: 0.01 },
      { description: "A ball's radius, times its atom's (a bead drawn as spacefill)." },
    ),
    stickSize: PD.Numeric(
      2 / 3,
      { min: 0.01, max: 1, step: 0.01 },
      { description: "A stick's radius, times that of the smaller of its balls." },
    ),
    sticksUntil: PD.Numeric(
      LodBallsUntil,
      { min: 0.05, max: 2, step: 0.05 },
      {
        description:
          'How far balls and sticks are drawn, in Å a pixel covers: solid spheres after. Farther costs more, all behind their gaps being drawn too. Without levels by `lodPixelSize`, at any distance.',
      },
    ),
    stickMinPixels: Cylinders.getStickMinPixelsParam(),
    stickMemory: PD.Numeric(
      256,
      { min: 0, max: 4096, step: 32 },
      {
        description:
          'The MiB of the sticks kept, made for the targets near the view; over them the ones no view drew lately are let go. 0: all kept.',
      },
    ),
  }),
  ...forType(['spacefill', 'ball-and-stick'], {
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
    lodTolerance: SurfaceLevelParams.lodTolerance,
  }),
  ...forType(['blob-surface', 'gaussian-surface', 'molecular-surface', 'cartoon'], {
    lodFarPixels: SurfaceLevelParams.lodFarPixels,
  }),
  ...forType(['blob-surface', 'gaussian-surface', 'molecular-surface', 'cartoon'], {
    lodFade: SurfaceLevelParams.lodFade,
  }),
  ...forType(['cartoon', 'blob-surface', 'gaussian-surface', 'molecular-surface'], {
    lodNearMemory: SurfaceLevelParams.lodNearMemory,
  }),
  ...forType(['blob-surface', 'gaussian-surface', 'molecular-surface'], {
    tryUseGpu: PD.Boolean(true, {
      description:
        "Make the surface on the GPU where it can (WebGPU). Experimental. With levels of detail a coarse grid for every target and finer ones for the targets a view is near, made as it draws them (to 2 Å with the quality by size, else to the quality's grid, 1 Å at the finest; a blob surface's grids by its blobs' size); without, every target at its own grid.",
    }),
  }),
  ...forType(['blob-surface', 'gaussian-surface', 'molecular-surface'], {
    lodClassTriangles: PD.Select<number | 'auto'>(
      'auto',
      [
        ['auto', 'Auto'],
        [0, 'Off'],
        [128, '128'],
        [512, '512'],
        [2048, '2048'],
      ],
      {
        description:
          "With levels of detail of a surface made on the GPU: the triangles of the largest surfaces drawn together by size, not each target's level by a draw of its own. The image is the same. More: less work for the CPU with thousands of targets, more for the GPU (vertices not shared). Auto: 512 with thousands of targets, else 128.",
        hideIf: (p: { lodTolerance: number; tryUseGpu: boolean }) => !p.lodTolerance || !p.tryUseGpu,
      },
    ),
  }),
  // a type's own memory of its levels of detail (`getTargetLodMemory`: what a target's props name `lodMemory`)
  ...forType('blob-surface', {
    blobLodMemory: PD.Numeric(
      256,
      { min: 0, max: 4096, step: 32 },
      {
        description:
          'With levels of detail of a blob surface made on the GPU: the MiB of the finer levels kept; over them the ones no view drew lately are let go. 0: all kept.',
        hideIf: (p: { lodTolerance: number; tryUseGpu: boolean }) => !p.lodTolerance || !p.tryUseGpu,
      },
    ),
  }),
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
    fallbackSize: PD.Numeric(
      1,
      { min: 0.01, max: 10, step: 0.01 },
      {
        description:
          "The radius factor of the atoms of a target without a trace (a lipid, a ligand), drawn as spacefill in the cartoon's place.",
      },
    ),
  }),
  ...forType(['cartoon', 'ball-and-stick'], {
    fallbackLod: PD.Vec3(Vec3(), undefined, {
      ...BaseGeometry.CullingLodCategory,
      description:
        "The range of the targets drawn as another type in this one's place (a cartoon's without a trace, ball & stick's without atoms, shapes and volumes), as `lod`: narrower where another representation draws them itself. All 0: as `lod`.",
      fieldLabels: { x: 'Min Distance', y: 'Max Distance', z: 'Overlap (Shader)' },
    }),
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
 * (`blobLodMemory`, `gaussianLodMemory`, `molecularLodMemory`, `cartoonLodMemory`); 0 for a type without
 */
export function getTargetLodMemory(props: {
  type: string;
  blobLodMemory?: number;
  gaussianLodMemory?: number;
  molecularLodMemory?: number;
  cartoonLodMemory?: number;
}) {
  if (props.type === 'blob-surface') return props.blobLodMemory ?? 0;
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
    ...SurfaceLevelParams,
    tryUseGpu: PD.Boolean(true, {
      description:
        "Make the surface on the GPU where it can (WebGPU, not flood-filled). With levels of detail those of the volumes a view is near, made as it draws them, the volume's own grid the finest.",
    }),
    isosurfaceLodMemory: PD.Numeric(
      256,
      { min: 0, max: 4096, step: 32 },
      {
        description:
          'With levels of detail of an isosurface made on the GPU: the MiB of the finer levels kept; over them the ones no view drew lately are let go. 0: all kept.',
        hideIf: (p: { lodTolerance: number; tryUseGpu: boolean }) => !p.lodTolerance || !p.tryUseGpu,
      },
    ),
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
  pageStore: PD.Select<'auto' | 'on'>(
    'auto',
    [
      ['auto', 'Tiled lists of spheres'],
      ['on', 'Every list'],
    ],
    {
      label: 'Page Store',
      description:
        "Which whole lists the GPU's page store draws (WebGPU): auto, a list written with tiles whose targets are all spheres (a tile view's always); every list, also an untiled one (ordered by tile once when drawn: a pass and a copy of its particles) and surfaces and traces, their levels picked by copy on the GPU, nothing rebuilt on the CPU as a view moves. Off the store a level's copies are merged on the CPU.",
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

/** the kinds of targets of a list, a bit each */
const TargetKinds = { structure: 1, volume: 2, shape: 4 } as const;
const targetKinds = new WeakMap<object, number>();

/** The kinds of `targets` (`TargetKinds`), kept: asked for with every view */
export function getTargetKinds(targets: ReadonlyMap<number, ParticleTarget>) {
  let kinds = targetKinds.get(targets);
  if (kinds !== undefined) return kinds;
  kinds = 0;
  for (const { kind } of targets.values()) {
    if (kind === 'structure' || kind === 'sites') kinds |= TargetKinds.structure;
    else if (kind === 'volume' || kind === 'shape') kinds |= TargetKinds[kind];
    if (kinds === 7) break;
  }
  targetKinds.set(targets, kinds);
  return kinds;
}

export function hasTargetKind(targets: ReadonlyMap<number, ParticleTarget>, kind: keyof typeof TargetKinds) {
  return (getTargetKinds(targets) & TargetKinds[kind]) !== 0;
}

/**
 * The memory (MiB) of the levels of detail kept of a list of `targets`: of those made on the GPU, or (`near`) of the
 * surfaces made on the CPU for near copies. Its structures' and its volumes' together, of the kinds it has with such
 * levels; 0 (all kept) where one's is
 */
export function getListLodMemory(
  props: Pick<ParticleTargetRepresentationProps, 'structure' | 'volume'>,
  targets: ReadonlyMap<number, ParticleTarget> | undefined,
  near = false,
) {
  const { structure, volume } = props;
  const own: number[] = [];
  const isLeveled = near ? structure.type !== 'spacefill' : `${structure.type}`.match(/surface|cartoon/);
  if (isLeveled && (!targets || hasTargetKind(targets, 'structure'))) {
    own.push(near ? (structure.lodNearMemory ?? 0) : getTargetLodMemory(structure));
  }
  if (targets && hasTargetKind(targets, 'volume') && volume?.type === 'isosurface') {
    own.push((near ? volume.lodNearMemory : volume.isosurfaceLodMemory) ?? 0);
  }
  return own.some((m) => !(m > 0)) ? 0 : own.reduce((sum, m) => sum + m, 0);
}

/** What the levels of a list with volume targets are by besides its targets' props */
export interface VolumeTargetLod {
  /** how much larger than its volume the largest copy is (`scaleByRadius`), rounded up (`RadiusSteps`) */
  readonly lodScale: number;
}

/**
 * The steps of a doubling the largest copy's radius is rounded up to: the surfaces are of the ranges of their levels,
 * made again for others, not for each frame of a trajectory whose radii change a little
 */
const RadiusSteps = 4;

/** The levels of the volume targets of a list; none: it has none */
export function getVolumeTargetLod(
  props: ParticleTargetRepresentationProps,
  targets: ReadonlyMap<number, ParticleTarget>,
  maxRadius: () => number = () => 1,
): VolumeTargetLod | undefined {
  if (!hasTargetKind(targets, 'volume')) return undefined;
  const radius = props.volume.scaleByRadius ? maxRadius() : 1;
  return { lodScale: radius > 0 ? 2 ** (Math.ceil(Math.log2(radius) * RadiusSteps) / RadiusSteps) : 1 };
}

/** The first grid a list of `targets` has a level of its surfaces made on the GPU at (`getSurfaceTargetGpuFirst`) */
export function getTargetLodFirst(
  props: ParticleTargetRepresentationProps,
  targets: ReadonlyMap<number, ParticleTarget>,
) {
  const own = { ...props, ...props.structure } as Partial<SurfaceTargetGpuLevelProps & { quality: VisualQuality }>;
  const { quality, resolution, lodTolerance, tryUseGpu } = own;
  // no such levels: nothing of the list by them
  if (!tryUseGpu || !lodTolerance) return 0;
  return getSurfaceTargetGpuFirst({ ...own, resolution: getQualityProps({ quality, resolution }).resolution }, () => {
    for (const target of targets.values()) if (target.kind === 'sites') return true;
    return false;
  });
}

/**
 * The props of a target drawn as spheres in a cartoon's or a ball & stick's place: its atoms, or beads. Of another size
 * factor and density than the others and than each other, material uniforms, so of materials of their own
 * (`getTargetMaterialId`)
 */
export const TargetStandIn = 'targetStandIn';

export function getTargetStandIn(props: ParticleTargetProps) {
  return (props as { [TargetStandIn]?: 'atoms' | 'beads' })[TargetStandIn];
}

/** The material of a target's object: its representation's `materialId`, of a stand-in one apart (never -1: none shared) */
export function getTargetMaterialId(props: ParticleTargetProps, materialId: number) {
  const standIn = getTargetStandIn(props);
  return standIn ? -(2 * materialId + (standIn === 'beads' ? 2 : 3)) : materialId;
}

/**
 * How solid a cartoon and balls & sticks are, times what is drawn solid (`density`): as in the structure
 * representations of the types, 0.1 and 0.5
 */
const SparseDensity = 0.2;

/**
 * Create a provider that flattens the representation props for a single target: common props
 * with the group for the target's kind merged on top, with quality-derived props resolved
 * against the target's own data (e.g. sphere detail from the number of spheres).
 *
 * The per-kind flattening is done once up front and the quality resolution is memoized per
 * target data object, since targets are commonly shared between many particles and the work
 * would otherwise be repeated for every target on every update.
 *
 * Create one provider per update; it holds the props by value. `lodFirst`: of the list's
 * targets (`getTargetLodFirst`), for what makes or draws its surfaces' levels; `volumeLod`: as that, of its volumes'
 * (`getVolumeTargetLod`).
 */
export function createParticleTargetPropsProvider(
  props: ParticleTargetRepresentationProps,
  lodFirst?: number,
  volumeLod?: VolumeTargetLod,
): ParticleTargetPropsProvider {
  const { structure, shape, volume, density, ...rest } = props;
  const { colorLevels, colorLevelOverlap } = structure;
  const { type, fallbackLod, fallbackSize } = structure;
  const hasFallbacks = type === 'cartoon' || type === 'ball-and-stick';
  // shapes and volumes as the type: a material uniform, one for all meshes of the representation's material
  const common = { ...rest, density: hasFallbacks ? density * SparseDensity : density };
  // the range of what this type does not draw itself: its own where given one (`VisualBands.without`)
  const fallback = hasFallbacks && fallbackLod && !Vec3.isZero(fallbackLod) ? { ...common, lod: fallbackLod } : common;
  const { siteColor } = structure;
  // of ball & stick, by its own size: the balls' size factor, the element colors at the distance spacefill's have them
  // (`radius` an atom's on screen, not its ball's)
  const balls = {
    sizeFactor: structure.ballSize,
    // a cylinder's radius times it (`Cylinders`)
    sizeAspectRatio: structure.stickSize,
    lodBalls: LodBallsGrowth,
    lodBallsUntil: structure.sticksUntil,
    lodBare: true,
    siteColor:
      siteColor.name === 'element'
        ? {
            ...siteColor,
            params: { ...siteColor.params, radius: siteColor.params.radius.map((r) => r * structure.ballSize) },
          }
        : siteColor,
  };
  // in the type's place: beads as they are, a cartoon's atoms by their factor
  const beads = { type: 'spacefill', sizeFactor: 1, lod: fallback.lod, density, [TargetStandIn]: 'beads' };
  const atoms = {
    type: 'spacefill',
    sizeFactor: fallbackSize ?? 1,
    lod: fallback.lod,
    density,
    [TargetStandIn]: 'atoms',
  };
  const getOwn = (target: ParticleTarget) => {
    if (!hasFallbacks || !(target.kind === 'sites' || target.kind === 'structure')) return;
    if (type === 'cartoon' && hasTargetTrace(target)) return;
    if (!hasTargetAtoms(target)) return beads;
    return type === 'cartoon' ? atoms : balls;
  };
  // `lodSlots`: as many levels as the volumes' its surfaces are merged with
  const levels = { lodMemory: getTargetLodMemory(structure), lodFirst, lodSlots: volumeLod && VolumeTargetSlots };
  const bases = {
    // `lodMemory`: its type's own (`getTargetLodMemory`), what the types' geometries read
    structure: { ...common, ...structure, ...levels } as ParticleTargetProps,
    // sites drawn as a structure's elements are
    sites: { ...common, ...structure, ...levels } as ParticleTargetProps,
    // of the list's levels of color, those by group none of a shape: a page store draws its mesh with the surfaces' in
    // one object
    shape: { ...fallback, ...shape, colorLevels, colorLevelOverlap } as ParticleTargetProps,
    // those by the list alone: no table by a grid's cells
    volume: {
      ...fallback,
      ...volume,
      ...volumeLod,
      colorLevels: colorLevels?.filter((l) => isListColoring(l.coloring)),
      colorLevelOverlap,
    } as ParticleTargetProps,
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
      const base = bases[target.kind];
      const own = getOwn(target);
      const flat = (own ? { ...base, ...own } : base) as ParticleTargetProps;
      // sites' auto quality by their count, as a structure's by its elements
      const quality =
        target.kind === 'sites' && flat.quality === 'auto'
          ? { ...flat, quality: getElementCountQuality(target.sites.count) }
          : flat;
      const qualityProps = getQualityProps(quality, data);
      // atoms and beads of one quality: other props
      const key = `${target.kind}|${!own ? '' : own === beads ? 'beads' : 'atoms'}|${JSON.stringify(qualityProps)}`;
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
