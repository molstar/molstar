/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParticleSites } from '@molstar/model/model/particles/particle-list';
import { clampDimension } from '@molstar/graphics/geo/geometry/lod-levels';

// A sites target's layout dimension (1 a fiber, 2 a sheet, 3 compact): its spheres' strides by it
// (`getDimensionStrides`), so a sheet and compact targets in one store draw strides of their own at one distance
// (`levels-of-detail.md` §7).

/**
 * The dimension of the layout of `sites`: the one they carry (the data's, or the whole's estimated before a coarse
 * read: `ParticleSites.coarsen`), else estimated once of them (`ParticleSites.getDimension`); clamped to [1, 3]
 */
export function getSitesDimension(sites: ParticleSites): number {
  return clampDimension(ParticleSites.getDimension(sites));
}
