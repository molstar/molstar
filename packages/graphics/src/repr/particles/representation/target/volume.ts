/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Sphere3D } from '@molstar/core/math/geometry';
import { ValueCell } from '@molstar/core/util/value-cell';
import { Grid, Volume } from '@molstar/model/model/volume';
import type { Theme } from '@molstar/graphics/theme/theme';
import type { VisualContext } from '../../../visual.js';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import {
  getLodPixelLevelCount,
  LodChainDefaults,
  LodCompactDimension,
} from '@molstar/graphics/geo/geometry/lod-levels';
import { MeshLodFade, type MeshLodLevel, setMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import type { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import type { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import type { VertexArena } from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { LodFadeBy } from '@molstar/graphics/gl/lod-pixels';
import type { VolumeIsosurfaceProps } from '../../../volume/isosurface.js';
import {
  createVolumeLevelMesh,
  createVolumeLevelTextureMesh,
  getVolumeLevels,
  getVolumeLevelsGpuFallbackReason,
  getVolumeLevelStarts,
  getVolumeRegion,
} from '../../../volume/levels.js';
import { createVolumeSphereImpostor, createVolumeSphereMesh, type VolumeSphereProps } from '../../../volume/dot.js';
import { checkSphereImpostorSupport } from '../../../structure/visual/util/common.js';
import { createTargetOctahedron, getReachPast, getTargetFarStart } from './surface-levels.js';
import type { SurfacePoints } from './surface-points.js';

/** The subset of representation props needed to build a volume target geometry. */
export type VolumeTargetProps = VolumeIsosurfaceProps &
  Pick<VolumeSphereProps, 'perturbPositions' | 'sizeFactor' | 'detail' | 'lodPixelSize'> & {
    type: string;
    tryUseImpostor: boolean;
  } & Partial<VolumeTargetLevelProps>;

/** What the levels of a volume target's isosurface are by */
interface VolumeTargetLevelProps {
  tryUseGpu: boolean;
  lodTolerance: number;
  lodFade: number;
  lodFadeBy: LodFadeBy;
  lodFarPixels: number;
  /** how much larger than they are its largest copy is drawn (`scaleByRadius`) */
  lodScale: number;
  /** the level its surface is of (`TargetVolumeLevel`) */
  lodVolumeLevel: number;
  /** the arena its surface is made in (`VertexArena`) */
  lodArena: () => VertexArena | undefined;
}

/**
 * The grids a volume target's isosurface has a level of, its far octahedron after them; the coarsest of a volume with
 * more left out. The same for every volume, whatever its size, and as many for the surfaces of structures in a list with
 * volumes (`lodSlots`, which have no more grids: `getSurfaceTargetGpuLevelGrids`): a merged object's members have as many
 * levels each
 */
export const VolumeTargetSlots = 6;

/** The prop of the level a volume target's isosurface is made at (0, none: its own grid) */
export const TargetVolumeLevel = 'lodVolumeLevel';

/**
 * The dots of a volume its coarsest level of them has at most, about. Why so many: 100,000 copies of them draw in a few
 * milliseconds, and fewer show a far copy as a cluster of balls
 */
const FarDots = 700;

/**
 * The stride step (`LodChain`) of a volume target's levels of `count` dots: the one that leaves `FarDots` at the last of
 * the four (whose strides shrink by the size factor's cube, `getDimensionStrides`), never below the chain's own. Why not
 * more levels: a sphere's data holds four (`levels-of-detail.md` §7)
 */
export function getVolumeDotStrideStep(count: number, sizeFactor: number) {
  const last = getLodPixelLevelCount(1) - 1;
  const stride = (count / FarDots) * Math.pow(sizeFactor, LodCompactDimension);
  return Math.max(LodChainDefaults.strideStep, Math.round(Math.pow(stride, 1 / last)));
}

export function volumeTargetUseImpostor(props: VolumeTargetProps, graphics?: GraphicsContext): boolean {
  return props.tryUseImpostor && checkSphereImpostorSupport(graphics);
}

/** Whether a volume target's isosurface is made into the vertex arena, by compute kernels (WebGPU) */
export function volumeTargetUseGpu(volume: Volume, props: VolumeTargetProps, graphics?: GraphicsContext): boolean {
  return !!props.tryUseGpu && !getVolumeLevelsGpuFallbackReason(volume, props, graphics);
}

/** What a volume target's isosurface encloses, as a target's points (its far octahedron, where that starts) */
export function getVolumeSurfacePoints(volume: Volume, props: VolumeTargetProps): SurfacePoints {
  const region = getVolumeRegion(volume, props);
  return { count: region.count, position: (_, out) => out, radius: () => 0, region };
}

/** Where a volume target's far level starts (Å a pixel covers) */
export function getVolumeTargetFarStart(volume: Volume, props: VolumeTargetProps) {
  return getTargetFarStart(getVolumeSurfacePoints(volume, props), props.lodFarPixels) * (props.lodScale ?? 1);
}

/**
 * Where the levels of a volume target's isosurface start (Å a pixel covers), the finest (0) first: each where the half
 * of one of its cells is `lodTolerance` pixels. Of its largest copy where its copies are of sizes
 */
export function getVolumeTargetStarts(volume: Volume, props: VolumeTargetProps): number[] {
  const { cells } = getVolumeLevels(volume, props.wrap);
  const tolerance = props.lodTolerance! / (props.lodScale ?? 1);
  return getVolumeLevelStarts(cells.slice(0, VolumeTargetSlots), tolerance);
}

/** The points of a grid a level costs as much to make of as a structure's at 1 Å (`getSurfaceLevelCost`) */
const LevelCostPoints = 1 << 22;

/** The levels of a volume target's isosurface made on the GPU, each its props, its range and what it costs to make */
export function getVolumeTargetGpuLevels<P extends object>(volume: Volume, props: P) {
  const own = props as unknown as VolumeTargetProps;
  if (!(own.lodTolerance! > 0)) return undefined;
  const { grids, cells } = getVolumeLevels(volume, own.wrap);
  const starts = getVolumeTargetStarts(volume, own);
  const last = starts.length - 1;
  const levels = Array.from({ length: VolumeTargetSlots }, (_, j) => ({
    ...props,
    [TargetVolumeLevel]: Math.min(j, last),
    lodRange: [starts[j] ?? Infinity, starts[j + 1] ?? Infinity, j] as const,
  }));
  const costs = levels.map((_, j) => {
    const { dim } = grids[Math.min(j, last)];
    return (dim[0] * dim[1] * dim[2]) / LevelCostPoints;
  });
  const points = getVolumeSurfacePoints(volume, own);
  // a coarser surface reaches past what the finest encloses, never past the grid
  const { center, radius } = Grid.getBoundingSphere(volume.grid);
  const { region } = points;
  const most = radius + Math.hypot(...center.map((c, k) => c - region!.octahedron.origin[k])) - region!.reach;
  const reach = Math.max(0, Math.min(2 * cells[last], most));
  return { levels, count: last + 1, costs, points, reach };
}

/**
 * The geometry for a volume target: a dot per above-threshold cell, or an isosurface, with levels of detail where given
 * a tolerance (`VolumeTargetLevelProps`). It is instanced at each particle position.
 */
export function createVolumeTargetGeometry(
  ctx: VisualContext,
  volume: Volume,
  theme: Theme,
  props: VolumeTargetProps,
  graphics?: GraphicsContext,
  existing?: Spheres | Mesh,
): Spheres | Mesh | Promise<Mesh> {
  if (props.type === 'dot') {
    const dotProps = props as unknown as VolumeSphereProps;
    if (!volumeTargetUseImpostor(props, graphics)) {
      return createVolumeSphereMesh(ctx, volume, 0, theme, dotProps, existing?.kind === 'mesh' ? existing : undefined);
    }
    // not as large as covers what all do: the levels' distances are the same for all targets, so they merge, and the
    // pixels larger dots fill are most of the time of many copies
    const spheres = existing?.kind === 'spheres' ? existing : undefined;
    return createVolumeSphereImpostor(ctx, volume, 0, theme, dotProps, spheres, false);
  }
  return createVolumeTargetMesh(ctx, volume, theme, props, existing?.kind === 'mesh' ? existing : undefined);
}

/** A volume target's isosurface at a level (`TargetVolumeLevel`) in the vertex arena */
export function createVolumeTargetTextureMesh(
  graphics: GraphicsContext & { compute: ComputeContext },
  volume: Volume,
  props: VolumeTargetProps,
  existing?: TextureMesh,
): Promise<TextureMesh> {
  return createVolumeLevelTextureMesh(
    graphics,
    volume,
    props[TargetVolumeLevel] ?? 0,
    props,
    existing,
    props.lodArena?.(),
  );
}

/**
 * A volume target's isosurface on the CPU, its levels from `TargetVolumeLevel` on and its far octahedron as ranges of
 * one mesh; the finer levels' ranges draw the finest made. As many ranges for every volume (`VolumeTargetSlots`)
 */
async function createVolumeTargetMesh(
  ctx: VisualContext,
  volume: Volume,
  theme: Theme,
  props: VolumeTargetProps,
  existing?: Mesh,
) {
  const first = props[TargetVolumeLevel] ?? 0;
  const mesh = await createVolumeLevelMesh(ctx, volume, first, theme, props, existing);
  const tolerance = props.lodTolerance ?? 0;
  if (!(tolerance > 0)) return setMeshLodLevels(mesh, []);

  const starts = getVolumeTargetStarts(volume, props);
  const farStart = getVolumeTargetFarStart(volume, props);
  const coarser: MeshLodLevel[] = [];
  let grown = 0;
  const add = (level: Mesh | undefined, start: number) => {
    if (level) {
      const v = level.vertexBuffer.ref.value;
      grown = Math.max(grown, getReachPast(v, level.vertexCount, mesh.boundingSphere));
    }
    coarser.push({ mesh: level, error: start * tolerance });
  };
  for (let j = 1; j < VolumeTargetSlots; ++j) {
    const start = Math.min(starts[j] ?? Infinity, farStart);
    const isMade = j > first && start < farStart;
    add(isMade ? await createVolumeLevelMesh(ctx, volume, j, theme, props) : undefined, start);
  }
  add(createTargetOctahedron(getVolumeSurfacePoints(volume, props)), farStart);

  const sphere = Sphere3D.clone(mesh.boundingSphere);
  setMeshLodLevels(mesh, coarser, tolerance, props.lodFade ?? MeshLodFade, [], false, props.lodFadeBy);
  ValueCell.update(mesh.lodLevels, Object.assign(mesh.lodLevels.ref.value, { own: true }));
  if (grown > 0) mesh.setBoundingSphere(Sphere3D.expand(Sphere3D(), sphere, grown));
  return mesh;
}

/** Whether the volume geometry must be rebuilt because relevant props changed. */
export function volumeTargetGeometryPropsChanged(
  volume: Volume,
  oldProps: VolumeTargetProps,
  newProps: VolumeTargetProps,
  graphics?: GraphicsContext,
): boolean {
  if (!Volume.IsoValue.areSame(oldProps.isoValue, newProps.isoValue, volume.grid.stats)) return true;
  if (newProps.type === 'dot') {
    return (
      newProps.perturbPositions !== oldProps.perturbPositions ||
      // in a spatial order only where they have levels
      (newProps.lodPixelSize > 0 && !(oldProps.lodPixelSize > 0)) ||
      (!volumeTargetUseImpostor(newProps, graphics) &&
        (newProps.sizeFactor !== oldProps.sizeFactor || newProps.detail !== oldProps.detail))
    );
  }
  return (
    newProps.wrap !== oldProps.wrap ||
    newProps.floodfill !== oldProps.floodfill ||
    VolumeLevelPropKeys.some((k) => newProps[k] !== oldProps[k])
  );
}

const VolumeLevelPropKeys = [
  'lodTolerance',
  'lodFade',
  'lodFadeBy',
  'lodFarPixels',
  'lodScale',
  TargetVolumeLevel,
] as const;

/** Whether switching the geometry kind requires recreating the render object. */
export function volumeTargetMustRecreate(oldProps: VolumeTargetProps, newProps: VolumeTargetProps): boolean {
  return oldProps.type !== newProps.type || oldProps.tryUseImpostor !== newProps.tryUseImpostor;
}

/** Whether the impostor dot size factor changed (impostor spheres carry size as a uniform). */
export function volumeTargetSizeFactorChanged(
  oldProps: VolumeTargetProps,
  newProps: VolumeTargetProps,
  graphics?: GraphicsContext,
): boolean {
  return (
    newProps.type === 'dot' &&
    volumeTargetUseImpostor(newProps, graphics) &&
    newProps.sizeFactor !== oldProps.sizeFactor
  );
}
