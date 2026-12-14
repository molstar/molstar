/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { PrincipalAxes } from '@molstar/core/math/linear-algebra/matrix/principal-axes';
import { ParticleSites } from '@molstar/model/model/particles/particle-list';
import type { Structure } from '@molstar/model/model/structure';
import type { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { type MeshLodLevel, setMeshLodLevels } from '@molstar/graphics/geo/geometry/mesh/mesh-levels';
import { SurfaceLevelError } from '../../../structure/visual/util/surface-levels.js';

/**
 * `mesh` (a target's surface, its grid `finest`) with its levels of detail (`tolerance` above 0): the surface at those
 * of `grids` of at least twice its own spacing (`build`'s), as ranges of the one mesh (`setMeshLodLevels`): an
 * instance drawn at the level of its distance. All made with the mesh: one geometry for a target's instances, small
 * against them. `grids` are the same for every target of a kind whatever its quality and size: their meshes' ranges
 * are then the same, and the targets of a list merge (a merged object is of one set of ranges, `getMergeLodKey`; the
 * quality by a target's size would give each its own ladder). None coarser than `maxGrid` (`getSurfaceMaxGrid`)
 */
export async function setTargetSurfaceLevels(
  mesh: Mesh,
  finest: number,
  tolerance: number,
  grids: readonly number[],
  build: (grid: number) => Promise<Mesh>,
  maxGrid = Infinity,
) {
  const coarser: MeshLodLevel[] = [];
  if (tolerance > 0) {
    let covers = true;
    for (const grid of grids) {
      let level: Mesh | undefined;
      // a level of at least twice the finest's spacing, its grid as it is
      if (covers && grid >= 2 * finest && grid <= maxGrid) {
        level = await build(grid);
        // a grid too coarse for the target (nothing of it left, or parts of it gone): no level of it, nor coarser ones
        if (!coversSurface(level, mesh, grid)) {
          covers = false;
          level = undefined;
        }
      }
      // without a surface of its own the level before's: the ranges every target's
      coarser.push({ mesh: level, error: SurfaceLevelError * grid });
    }
  }
  return setMeshLodLevels(mesh, coarser, tolerance > 0 ? tolerance : undefined);
}

/** The box of a mesh's vertices: its lower corner, then its upper one */
function getVertexBox(mesh: Mesh) {
  const v = mesh.vertexBuffer.ref.value;
  const box = [Infinity, Infinity, Infinity, -Infinity, -Infinity, -Infinity];
  for (let i = 0, il = mesh.vertexCount * 3; i < il; i += 3) {
    for (let k = 0; k < 3; ++k) {
      if (v[i + k] < box[k]) box[k] = v[i + k];
      if (v[i + k] > box[k + 3]) box[k + 3] = v[i + k];
    }
  }
  return box;
}

/**
 * Whether `level` (a surface at a grid of `resolution`) still is of all that `finest` is: any of it, and reaching as
 * far to every side within two of its cells (a part smaller than the grid is not in it)
 */
function coversSurface(level: Mesh, finest: Mesh, resolution: number) {
  if (level.triangleCount === 0) return false;
  const a = getVertexBox(level);
  const b = getVertexBox(finest);
  for (let k = 0; k < 6; ++k) {
    if (Math.abs(a[k] - b[k]) > 2 * resolution) return false;
  }
  return true;
}

/** The points a target's thinnest extent is taken of at most: every n-th of more */
const MaxGridPoints = 2048;

/**
 * The coarsest grid (Å) a surface of the points at `positions` (x, y, z each), of radius `radius`, is still one at: its
 * thinnest half extent (of its principal axes' box) out by the radius. At a coarser grid few of its cells, or none,
 * are within it (a lipid, 6 Å across, at 8 Å: a surface of a dozen triangles or none, its copies gone from a view)
 */
export function getSurfaceMaxGrid(positions: ArrayLike<number>, radius: number) {
  if (positions.length < 9) return radius;
  const { dirA, dirB, dirC } = PrincipalAxes.ofPositions(positions as number[]).boxAxes;
  const thinnest = Math.min(Vec3.magnitude(dirA), Vec3.magnitude(dirB), Vec3.magnitude(dirC));
  return Number.isFinite(thinnest) ? thinnest + radius : radius;
}

const maxGrids = new WeakMap<object, number>();

/** `getSurfaceMaxGrid` of a structure target's elements (an atom's radius about) */
export function getStructureSurfaceMaxGrid(structure: Structure) {
  let maxGrid = maxGrids.get(structure);
  if (maxGrid === undefined) {
    const step = Math.max(1, Math.ceil(structure.elementCount / MaxGridPoints));
    const positions: number[] = [];
    const p = Vec3();
    let k = 0;
    for (const unit of structure.units) {
      const { elements, conformation } = unit;
      for (let i = 0, il = elements.length; i < il; ++i, ++k) {
        if (k % step !== 0) continue;
        conformation.position(elements[i], p);
        positions.push(p[0], p[1], p[2]);
      }
    }
    maxGrid = getSurfaceMaxGrid(positions, 1.7);
    maxGrids.set(structure, maxGrid);
  }
  return maxGrid;
}

/** `getSurfaceMaxGrid` of a sites target's sites, the radius their largest */
export function getSitesSurfaceMaxGrid(sites: ParticleSites) {
  let maxGrid = maxGrids.get(sites);
  if (maxGrid === undefined) {
    const step = Math.max(1, Math.ceil(sites.count / MaxGridPoints));
    const positions: number[] = [];
    const p = Vec3();
    let radius = 0;
    for (let i = 0; i < sites.count; i += step) {
      ParticleSites.getPosition(sites, i, p);
      positions.push(p[0], p[1], p[2]);
      radius = Math.max(radius, ParticleSites.getRadius(sites, i));
    }
    maxGrid = getSurfaceMaxGrid(positions, radius);
    maxGrids.set(sites, maxGrid);
  }
  return maxGrid;
}

/**
 * The levels of a target's surface made on the GPU (`levels`, the finest first, each with its grid and range) for a
 * target of `maxGrid`: a level of a coarser grid at the coarsest one within it, over its own range (every target's
 * ranges the same). `levels` itself where all are within
 */
export function capSurfaceLevels<P extends { resolution: number }>(
  levels: readonly P[],
  maxGrid: number,
): readonly P[] {
  let cap = 0;
  while (cap < levels.length - 1 && levels[cap + 1].resolution <= maxGrid) cap += 1;
  if (cap === levels.length - 1) return levels;
  return levels.map((level, j) => (j > cap ? { ...level, resolution: levels[cap].resolution } : level));
}
