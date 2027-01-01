/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  adjustBlobSurfaceResolution,
  type BlobDensityProps,
  BlobMaxResolution,
} from '../../../structure/visual/util/blob-surface.js';
import { SurfaceLevelError } from '../../../structure/visual/util/surface-levels.js';

/** What the levels of a target's surface extracted on the GPU read of its props: a Gaussian's, a molecular one's, a blob one's */
export interface SurfaceTargetGpuLevelProps {
  resolution: number;
  lodTolerance: number;
  tryUseGpu?: boolean;
  lodFirst?: number;
  /** the levels it has at least, those past its grids of no range: a list's volumes' (`VolumeTargetSlots`) */
  lodSlots?: number;
  quality?: string;
  type?: string;
  blobSize?: number;
  blobMethod?: BlobDensityProps['blobMethod'];
  blobShape?: BlobDensityProps['blobShape'];
  adjustResolution?: boolean;
}

/**
 * The grids (Å) of the levels of a target's surface extracted on the GPU, the finest first, the same for every target
 * (a level's merge): the coarsest of every target, a finer one of the targets a view draws a copy of within its
 * distances, made as it does (`ParticleTargetRepresentation`). So the finest is what the targets near a view afford,
 * whatever the model's size
 */
export const GaussianSurfaceTargetGpuLevelGrids: readonly number[] = [1, 2, 4, 8, 16, 32];
/**
 * The finest quality's grid (Å, before it is coarsened to the blobs' size) of a blob surface's levels, the finest made
 * with the quality by a target's size (`auto`): 2.6 Å at a `blobSize` of 30. Finer than a structure's
 * (`BlobAutoFinestResolution`): a protein is a few blobs, angular at 5.2 Å close up
 */
const BlobTargetGpuAutoGrid = 0.5;
/** The coarsest grid (Å) of a blob surface's levels: the blobs' own limit (`adjustBlobSurfaceResolution`) */
const BlobCoarsestGrid = BlobMaxResolution;

/**
 * As `GaussianSurfaceTargetGpuLevelGrids`, of the surface of `props`: a blob one's by the size of its blobs, not of its
 * atoms, from what its finest grid (`BlobTargetGpuAutoGrid`) is for them, each twice the one before (at a `blobSize`
 * of 30: 2.6, 5.2, 10.4 and 20 Å), two at least; without `adjustResolution` from that grid itself
 */
export function getSurfaceTargetGpuLevelGrids(props: Partial<SurfaceTargetGpuLevelProps>): readonly number[] {
  if (props.type !== 'blob-surface') return GaussianSurfaceTargetGpuLevelGrids;
  const finest = Math.min(getGrid(props, BlobTargetGpuAutoGrid), BlobCoarsestGrid / 2);
  const grids: number[] = [];
  // none but a little finer than the coarsest
  for (let g = finest; g < BlobCoarsestGrid / Math.SQRT2; g *= 2) grids.push(g);
  grids.push(BlobCoarsestGrid);
  return grids;
}

/** The grid the surface of `props` is made at for a quality's (`resolution`): a blob one's coarser by its blobs' size */
function getGrid(props: Partial<SurfaceTargetGpuLevelProps>, resolution: number) {
  const { type, adjustResolution, blobSize, blobMethod, blobShape } = props;
  return type === 'blob-surface' && adjustResolution && blobSize !== undefined && blobMethod && blobShape
    ? adjustBlobSurfaceResolution(resolution, { blobSize, blobMethod, blobShape })
    : resolution;
}

/**
 * The finest grid (Å) with the quality by a target's size (`auto`): a level finer is four times the triangles of the
 * copies at a view (a surface in the vertex arena shares no vertices), for a difference seen only with a copy filling
 * the view
 */
export const GaussianSurfaceTargetGpuAutoGrid = 2;

/** a level's grid made as it is: adjusted by the levels (`getSurfaceTargetGpuLevelGrids`) */
const LevelGridProps = { adjustResolution: false };

/** Whether a target's surface of `props` is extracted on the GPU in levels (`getSurfaceTargetGpuLevels`), none made */
export function hasSurfaceTargetGpuLevels(props: { lodTolerance?: number; tryUseGpu?: boolean }) {
  return (props.lodTolerance ?? 0) > 0 && !!props.tryUseGpu;
}

/**
 * The props of the levels of a target's surface extracted on the GPU (`getSurfaceTargetGpuLevelGrids`), each
 * with its grid and the range it is drawn over (as `getSurfaceLevels`), from its list's first grid on (`lodFirst`), as
 * many as its list's volumes have (`lodSlots`); none without a tolerance
 */
export function getSurfaceTargetGpuLevels<P extends SurfaceTargetGpuLevelProps>(props: P): P[] | undefined {
  if (!hasSurfaceTargetGpuLevels(props)) return;
  const grids = getSurfaceTargetGpuLevelGrids(props).slice(props.lodFirst ?? 0);
  const boundary = (j: number) => (SurfaceLevelError * grids[j]) / props.lodTolerance;
  // the finest made (`getSurfaceTargetGpuFinest`): a coarser level's offset to its size
  const lodFinest = grids[getSurfaceTargetGpuFinest(props)];
  const last = grids.length - 1;
  return Array.from({ length: Math.max(grids.length, props.lodSlots ?? 0) }, (_, j) => ({
    ...props,
    resolution: grids[Math.min(j, last)],
    ...(props.type === 'blob-surface' ? LevelGridProps : undefined),
    lodRange: [j === 0 ? 0 : j > last ? Infinity : boundary(j), j < last ? boundary(j + 1) : Infinity, j] as const,
    lodFinest,
  }));
}

/**
 * The finest level a target's surface is made at: the first of its quality's grid or coarser; with the quality by
 * the target's size (`auto`) of `GaussianSurfaceTargetGpuAutoGrid` (blobs: of `BlobTargetGpuAutoGrid`), whatever the
 * target's size (made for the targets a view is near alone). Of its list's levels (`lodFirst`)
 */
export function getSurfaceTargetGpuFinest(props: SurfaceTargetGpuLevelProps) {
  const grids = getSurfaceTargetGpuLevelGrids(props).slice(props.lodFirst ?? 0);
  const auto = props.type === 'blob-surface' ? BlobTargetGpuAutoGrid : GaussianSurfaceTargetGpuAutoGrid;
  const grid = getGrid(props, props.quality === 'auto' ? auto : props.resolution);
  let finest = 0;
  while (finest < grids.length - 1 && grids[finest] < grid * 0.999) finest++;
  return finest;
}

/**
 * The first of the grids (`getSurfaceTargetGpuLevelGrids`) a list has a level of: the finest any target of its
 * `quality` is made at (`props`: of that quality, no target's own, which are coarser at most). Why not all of them: a
 * level holds a slot of each copy's index, made at or not. One for a list, its levels' count that of its merges.
 * With the quality by size (`auto`) the sites' is by their count (`hasSites`): any of them. Two grids at least: one is
 * not drawn in levels
 */
export function getSurfaceTargetGpuFirst(
  props: Omit<SurfaceTargetGpuLevelProps, 'lodTolerance' | 'lodFirst'>,
  hasSites: () => boolean,
) {
  if (props.quality === 'auto' && hasSites()) return 0;
  const finest = getSurfaceTargetGpuFinest({ ...props, lodTolerance: 0, lodFirst: 0 });
  return Math.min(finest, getSurfaceTargetGpuLevelGrids(props).length - 2);
}
