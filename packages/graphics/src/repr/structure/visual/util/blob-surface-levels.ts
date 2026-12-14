/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { adjustBlobSurfaceResolution, type BlobDensityProps } from './blob-surface.js';
import { getLevelGrids, MaxSurfaceLevelResolution } from './surface-levels.js';

// The grids of a blob surface's levels of detail, apart from its visuals: what places one geometry many times (a
// particle target) makes the same levels as ranges of one mesh.

type BlobGridProps = Pick<BlobDensityProps, 'blobSize' | 'blobMethod' | 'blobShape' | 'adjustResolution'>;

/**
 * The finest level's grid (Å, before it is coarsened to the blobs' size) with the quality by the structure's size
 * (`auto`): coarser than a surface of atoms' (`AutoFinestResolution`), a blob holding no detail that fine (3j3q
 * close up, a `blobSize` of 30: at 5.2 Å nearly as round as at 2.6 Å)
 */
export const BlobAutoFinestResolution = 1;

/**
 * The grids of a blob surface's levels of detail for its quality's grid (`getSurfaceLevelResolutions`), a grid what
 * the blobs' size makes of it (`adjustResolution`): from the finest (the quality's; `auto`:
 * `BlobAutoFinestResolution`'s, 5.2 Å at a `blobSize` of 30) to the coarsest (`MaxSurfaceLevelResolution`'s, the lowest quality's: small blobs
 * are lost past it; `auto`: the grid of the quality by the structure's size)
 */
export function getBlobSurfaceLevelResolutions(resolution: number, auto: boolean, props: BlobGridProps) {
  const grid = (r: number) => (props.adjustResolution ? adjustBlobSurfaceResolution(r, props) : r);
  const finest = grid(auto ? Math.min(resolution, BlobAutoFinestResolution) : resolution);
  const coarsest = auto ? grid(resolution) : Math.max(grid(resolution), grid(MaxSurfaceLevelResolution));
  return getLevelGrids(finest, coarsest) ?? [resolution];
}
