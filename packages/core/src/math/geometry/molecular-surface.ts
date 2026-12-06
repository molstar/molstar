/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Fred Ludlow <fred.ludlow@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * ported from NGL (https://github.com/arose/ngl), licensed under MIT
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { RuntimeContext } from '@molstar/core/task';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { type DensityData, fillGridDim, type PositionData } from './common.js';
import type { Boundary } from './boundary.js';
import { GridLookup3D } from './lookup3d/grid.js';
import { Box3D } from './primitives/box3d.js';
import { Vec3 } from '../linear-algebra/3d/vec3.js';
import { Tensor } from '../linear-algebra/tensor.js';
import { Mat4 } from '../linear-algebra/3d/mat4.js';
import { FieldBricks, FieldBrickSize } from './field-bricks.js';

const TwoPi = 2 * Math.PI;
/** A circle's neighbours from shortly before where the last one was covered (`lastCover`): how far, from how many */
const CoverBack = 16;
const CoverFromNeighbours = 96;
const FieldBrickCells = FieldBrickSize ** 3;
/** The marking's test boxes, in cells a side: two a brick side (as the GPU field's) */
const MarkBoxSize = 4;

/**
 * Atoms of the same centre and SAS radius (offsets below 1e-4 Å) are not each other's neighbours, and a circle is not
 * classified against a twin of either of its atoms: their spheres touch everywhere, so whether one buries a circle on
 * them or obscures a face would depend on rounding. A twin adds nothing to the SAS; each writes its own (the same)
 * faces, arcs and points. The GPU field does the same
 */
export function isTwin(dx: number, dy: number, dz: number, dr: number) {
  return dx * dx + dy * dy + dz * dz < 1e-8 && Math.abs(dr) < 1e-4;
}

/**
 * The pseudo-angle length of the interval from `ps` to `pe` of half-width `α`: ends that rounded past each other undone
 * by `cos α`, a narrow interval (less than a quarter turn each side) a sliver of no length, a wide one (more than a third
 * of a turn each side) all round. A sliver's ends coincide where `cos α` rounds to 1, and without this its length wrapped
 * to a full turn, covering the circle all round (f32 on the GPU: arcs lost). The GPU field does the same
 */
function intervalLength(ps: number, pe: number, cosA: number) {
  let len = pe - ps;
  if (len < 0) len += 4;
  if (cosA > 0 && len > 2) return 0;
  if (cosA < -0.5 && len < 2) return 4;
  return len;
}

/** A monotone stand-in for the angle of a unit vector, in [0, 4) (no trigonometry) */
function pseudoAngle(x: number, y: number) {
  if (y >= 0) return x >= 0 ? y / (x + y) : 1 - x / (y - x);
  return x < 0 ? 2 - y / (-x - y) : 3 + x / (x - y);
}

/** A calculation's arrays of the current atom's neighbours, their intervals and segments (`growNeighbours`) */
interface NeighbourScratch {
  capacity: number;
  nbIndex: Int32Array<ArrayBuffer>;
  nbOrdinal: Int32Array<ArrayBuffer>;
  nbX: Float64Array<ArrayBuffer>;
  nbY: Float64Array<ArrayBuffer>;
  nbZ: Float64Array<ArrayBuffer>;
  nbR: Float64Array<ArrayBuffer>;
  nbRSq: Float64Array<ArrayBuffer>;
  ivK: Int32Array<ArrayBuffer>;
  ivO: Int32Array<ArrayBuffer>;
  segStart: Float64Array<ArrayBuffer>;
  segEnd: Float64Array<ArrayBuffer>;
  segStartIv: Int32Array<ArrayBuffer>;
  segEndIv: Int32Array<ArrayBuffer>;
  ivSx: Float64Array<ArrayBuffer>;
  ivSy: Float64Array<ArrayBuffer>;
  ivEx: Float64Array<ArrayBuffer>;
  ivEy: Float64Array<ArrayBuffer>;
}

function createNeighbourScratch(capacity: number): NeighbourScratch {
  return {
    capacity,
    nbIndex: new Int32Array(capacity),
    nbOrdinal: new Int32Array(capacity),
    nbX: new Float64Array(capacity),
    nbY: new Float64Array(capacity),
    nbZ: new Float64Array(capacity),
    nbR: new Float64Array(capacity),
    nbRSq: new Float64Array(capacity),
    ivK: new Int32Array(capacity),
    ivO: new Int32Array(capacity),
    segStart: new Float64Array(2 * capacity),
    segEnd: new Float64Array(2 * capacity),
    segStartIv: new Int32Array(2 * capacity),
    segEndIv: new Int32Array(2 * capacity),
    ivSx: new Float64Array(capacity),
    ivSy: new Float64Array(capacity),
    ivEx: new Float64Array(capacity),
    ivEy: new Float64Array(capacity),
  };
}

/**
 * The scratch of finished calculations, for the next: a structure of many small units made 17 arrays each (the NPC's
 * 92 k units of 4 beads: about 1.3 s of its build). Several, as calculations interleave where they yield; only sets of
 * at most `NeighbourScratchKept` neighbours (136 B each: at most about 140 KB a set), at most `NeighbourScratchPooled`
 * sets: never released, so bounded
 */
const neighbourScratchPool: NeighbourScratch[] = [];
const NeighbourScratchKept = 1024;
const NeighbourScratchPooled = 4;

//

export const MolecularSurfaceCalculationParams = {
  probeRadius: PD.Numeric(
    1.4,
    { min: 0, max: 10, step: 0.1 },
    { description: 'Radius of the probe tracing the molecular surface.' },
  ),
  resolution: PD.Numeric(0.5, { min: 0.01, max: 20, step: 0.01 }, { description: 'Grid resolution/cell spacing.' }),
};
export const DefaultMolecularSurfaceCalculationProps = PD.getDefaultValues(MolecularSurfaceCalculationParams);
export type MolecularSurfaceCalculationProps = typeof DefaultMolecularSurfaceCalculationProps;

/** The field, banded (`bricks`: its tensors read through them) or dense */
export type MolecularSurfaceData = DensityData & { bricks?: FieldBricks };

export async function calcMolecularSurface(
  ctx: RuntimeContext,
  position: Required<PositionData>,
  boundary: Boundary,
  maxRadius: number,
  box: Box3D | null,
  props: MolecularSurfaceCalculationProps,
  options?: {
    /**
     * Only the bricks of the band the marching cubes read (`bricks` of the result, `MarchingCubesParams` `bricks`):
     * 7qpd at 0.25 Å 836 → about 150 MiB. The field reads elsewhere as unvisited: for the marching cubes only
     * (`floodfill` walks the whole field)
     */
    bricks?: boolean;
  },
): Promise<MolecularSurfaceData> {
  // The field is the distance to the SAS (the union of the atoms' spheres of radius r + probe), the SES its level set
  // at the probe radius (Quan & Stamm, Mathematical analysis and calculation of molecular surfaces, JCP 2016, §3).
  // Inside the SAS the nearest point on it is on an exposed sphere patch, an exposed arc of a circle where two spheres
  // meet, or an exposed point where three meet (their thm 4.1, thm 4.2, cor. 4.1): the atom pass writes the first, the
  // circle pass the other two, each voxel keeping the least. Every candidate lies on the SAS, so none undercuts the
  // true distance, and the field is exact wherever a candidate reaches (`tube` for arcs and points).
  // Atom pass adapted from AstexViewer (Mike Hartshorn) by Fred Ludlow, and NGL's (Alexander Rose) EDT Surface class.

  // Occlusion only needs a yes/no, so it scans compact copies, not `neighbours` through `OrderedSet.getAt`
  // and scattered loads. An atom that obscures a point on the sphere of atom `a` is within `r_a + r_c` of
  // `a`, so in its `find` result (up to the last bit at exact tangency, where the old cross-atom `lastClip`
  // could still test it); the scan order and the `lastClip` slot never change the outcome.

  /** Neighbours of the current atom, without the atom itself: resolved index, ordinal, centre, radius, radius². */
  let nbCapacity = 0;
  let nbCount = 0;
  let nbIndex = new Int32Array(0);
  let nbOrdinal = new Int32Array(0);
  let nbX = new Float64Array(0);
  let nbY = new Float64Array(0);
  let nbZ = new Float64Array(0);
  let nbR = new Float64Array(0);
  let nbRSq = new Float64Array(0);
  /** Slot of the last obscuring atom in the list being scanned (very often the same in subsequent calls). */
  let lastClip = -1;

  /** The arrays below, from the pool or grown (`neighbourScratchPool`) */
  let scratch: NeighbourScratch | undefined;

  function useScratch(s: NeighbourScratch) {
    scratch = s;
    nbCapacity = s.capacity;
    nbIndex = s.nbIndex;
    nbOrdinal = s.nbOrdinal;
    nbX = s.nbX;
    nbY = s.nbY;
    nbZ = s.nbZ;
    nbR = s.nbR;
    nbRSq = s.nbRSq;
    ivK = s.ivK;
    ivO = s.ivO;
    segStart = s.segStart;
    segEnd = s.segEnd;
    segStartIv = s.segStartIv;
    segEndIv = s.segEndIv;
    ivSx = s.ivSx;
    ivSy = s.ivSy;
    ivEx = s.ivEx;
    ivEy = s.ivEy;
  }

  function growNeighbours(count: number) {
    useScratch(createNeighbourScratch(Math.max(64, 2 * count)));
  }

  /**
   * The angular intervals that neighbours cover on the current circle: the neighbour's resolved index and ordinal, the
   * ends as unit vectors in the circle's frame (below)
   */
  let ivK = new Int32Array(0);
  let ivO = new Int32Array(0);
  /**
   * Their union as segments sorted by start (pseudo-angles in [0, 4]) with the intervals that start and end each (-1: an
   * interval cut at 4, its rest from 0; those ends meet, never bound a gap), each interval folded in as it comes: the
   * gaps are the exposed arcs, and a circle covered all round is found as soon as it is (the GPU's `ses-circles`
   * alike). It replaced all intervals sorted by insertion and swept: quadratic in a circle's neighbours, hundreds at
   * large probes (7qpd at 0.5 Å, 5 Å: the classification 8.8 → 7.0 s; 1.4 Å: 330 → 282 ms). What is left is the loop
   * over a's neighbours, hundreds a circle at large probes
   */
  let segStart = new Float64Array(0);
  let segEnd = new Float64Array(0);
  let segStartIv = new Int32Array(0);
  let segEndIv = new Int32Array(0);
  let segments = 0;

  /**
   * `[st, en]` folded into the segments (sorted by start, overlapping or touching ones merged): placed after those of
   * a smaller or equal start, merged with the one before where it reaches it and with those after it reaches, as a sort
   * by start and a merge of all would (an end from the interval that reaches further, the earlier one's on a tie). A
   * circle's segments are few: shifts, not a search
   */
  function insertSegment(st: number, en: number, sIv: number, eIv: number) {
    let c = segments;
    while (c > 0 && segStart[c - 1] > st) --c;
    if (c > 0 && st <= segEnd[c - 1]) {
      // into the one before
      c -= 1;
      if (en > segEnd[c]) {
        segEnd[c] = en;
        segEndIv[c] = eIv;
      }
    } else {
      for (let i = segments; i > c; --i) {
        segStart[i] = segStart[i - 1];
        segEnd[i] = segEnd[i - 1];
        segStartIv[i] = segStartIv[i - 1];
        segEndIv[i] = segEndIv[i - 1];
      }
      segStart[c] = st;
      segEnd[c] = en;
      segStartIv[c] = sIv;
      segEndIv[c] = eIv;
      ++segments;
    }
    // those after it reaches merged into it
    let r = c + 1;
    while (r < segments && segStart[r] <= segEnd[c]) {
      if (segEnd[r] > segEnd[c]) {
        segEnd[c] = segEnd[r];
        segEndIv[c] = segEndIv[r];
      }
      ++r;
    }
    const removed = r - c - 1;
    if (removed > 0) {
      for (let i = c + 1; i + removed < segments; ++i) {
        segStart[i] = segStart[i + removed];
        segEnd[i] = segEnd[i + removed];
        segStartIv[i] = segStartIv[i + removed];
        segEndIv[i] = segEndIv[i + removed];
      }
      segments -= removed;
    }
  }
  /** The intervals' ends as unit vectors in the circle's frame */
  let ivSx = new Float64Array(0);
  let ivSy = new Float64Array(0);
  let ivEx = new Float64Array(0);
  let ivEy = new Float64Array(0);

  /**
   * Copy the current `lookup3d.find` result, skipping the query atom `self` (a resolved index).
   */
  function loadNeighbours(self: number) {
    const { count, indices: ordinals } = neighbours;
    if (count > nbCapacity) growNeighbours(count);
    const sx = px[self],
      sy = py[self],
      sz = pz[self],
      sr = radius[self];
    let c = 0;
    for (let j = 0; j < count; ++j) {
      const o = ordinals[j];
      const ai = OrderedSet.getAt(indices, o);
      if (ai === self) continue;
      const r = radius[ai];
      if (isTwin(px[ai] - sx, py[ai] - sy, pz[ai] - sz, r - sr)) continue;
      nbIndex[c] = ai;
      nbOrdinal[c] = o;
      nbX[c] = px[ai];
      nbY[c] = py[ai];
      nbZ[c] = pz[ai];
      nbR[c] = Math.abs(r); // the occlusion test squares r
      nbRSq[c] = r * r;
      ++c;
    }
    nbCount = c;
    lastClip = -1;
    lastBury = -1;
    lastCover = 0;
  }

  /**
   * Is the point at x,y,z inside any of the `count` spheres (centres `cx/cy/cz`, squared radii `cRSq`)?
   */
  function obscured(
    x: number,
    y: number,
    z: number,
    cx: Float64Array,
    cy: Float64Array,
    cz: Float64Array,
    cRSq: Float64Array,
    count: number,
  ) {
    if (lastClip !== -1) {
      const j = lastClip;
      const dx = cx[j] - x;
      const dy = cy[j] - y;
      const dz = cz[j] - z;
      if (dx * dx + dy * dy + dz * dz < cRSq[j]) return true;
      lastClip = -1;
    }

    for (let j = 0; j < count; ++j) {
      const dx = cx[j] - x;
      const dy = cy[j] - y;
      const dz = cz[j] - z;
      if (dx * dx + dy * dy + dz * dz < cRSq[j]) {
        lastClip = j;
        return true;
      }
    }

    return false;
  }

  /**
   * Is the projection `(dx, dy, dz) * ap + (vx, vy, vz)` onto the current atom's sphere obscured by a neighbour?
   */
  function projectionObscured(vx: number, vy: number, vz: number, dx: number, dy: number, dz: number, ap: number) {
    return obscured(dx * ap + vx, dy * ap + vy, dz * ap + vz, nbX, nbY, nbZ, nbRSq, nbCount);
  }

  /**
   * For each atom:
   *     Iterate over a subsection of the grid, for each point:
   *         If current value < 0.0, unvisited, set positive
   *
   *         If the delta distance would lower the grid value (raise it outside, in extended mode):
   *             Project this point onto surface of the atomic sphere
   *             If this projected point is not obscured by any other atom
   *                 set grid value to delta
   */
  function projectPointsRange(begI: number, endI: number) {
    for (let i = begI; i < endI; ++i) {
      const j = OrderedSet.getAt(indices, i);
      const vx = px[j],
        vy = py[j],
        vz = pz[j];
      const rad = radius[j];
      const rSq = rad * rad;
      const extended = ngPoints > 0;
      // deeper than `tube` the face is not the field's least where the field matters: within `tube` an arc, a point
      // or another face is less. Those voxels are only marked inside (no occlusion test: most voxels inside a SAS
      // ball are buried, and were tested once per ball holding them)
      const deep = rad - tube;
      const deepSq = deep > 0 ? deep * deep : -1;

      // a buried sphere (a circle, none with an exposed arc: an exposed patch of a sphere with a cap is bounded by
      // exposed arcs) has no exposed face: its voxels only marked inside, without its neighbours or the occlusion tests
      // (which would all fail)
      if (hasCircle[j - indexBase] && !exposed[j - indexBase]) {
        markInside(vx, vy, vz, rSq);
        continue;
      }

      lookup3d.find(vx, vy, vz, rad);
      loadNeighbours(j);

      // Number of grid points, round this up...
      const ng = Math.ceil(rad * scaleFactor) + ngPoints;

      // Center of the atom, mapped to grid points (take floor)
      const iax = Math.floor(scaleFactor * (vx - minX));
      const iay = Math.floor(scaleFactor * (vy - minY));
      const iaz = Math.floor(scaleFactor * (vz - minZ));

      // Extents of grid to consider for this atom
      const begX = Math.max(0, iax - ng);
      const begY = Math.max(0, iay - ng);
      const begZ = Math.max(0, iaz - ng);

      // Add two to these points:
      // - iax are floor'd values so this ensures coverage
      // - these are loop limits (exclusive)
      const endX = Math.min(dimX, iax + ng + 2);
      const endY = Math.min(dimY, iay + ng + 2);
      const endZ = Math.min(dimZ, iaz + ng + 2);

      for (let xi = begX; xi < endX; ++xi) {
        const dx = gridx[xi] - vx;
        for (let yi = begY; yi < endY; ++yi) {
          const dy = gridy[yi] - vy;
          const dxySq = dx * dx + dy * dy;
          const brXY = (xi >> 3) + (yi >> 3) * bDimX;
          const lxy = (xi & 7) * sX + (yi & 7) * sY;
          // the row cut to the ball (extended: the box, the voxels outside it too)
          let zBeg = begZ,
            zEnd = endZ;
          if (!extended) {
            const zzSq = rSq - dxySq;
            if (zzSq <= 0) continue;
            const zz = Math.sqrt(zzSq);
            zBeg = Math.max(begZ, Math.floor(scaleFactor * (vz - zz - minZ)));
            zEnd = Math.min(endZ, Math.ceil(scaleFactor * (vz + zz - minZ)) + 1);
          }
          for (let zi = zBeg; zi < zEnd; ) {
            const runEnd = Math.min(zEnd, (zi | zMask) + 1);
            const base = table[brXY + (zi >> zShift) * bDimXY];
            if (base < 0) {
              zi = runEnd;
              continue;
            }
            const off = base + lxy - (zi & ~zMask);
            for (; zi < runEnd; ++zi) {
              const dz = gridz[zi] - vz;
              const dSq = dxySq + dz * dz;

              if (dSq < rSq) {
                const idx = off + zi;
                // if unvisited, make positive
                if (data[idx] < 0.0) data[idx] *= -1;
                if (dSq < deepSq) continue;

                // Occlusion is tested only when the voxel would change (the outcome is the same).
                // Project on to the surface of the sphere:
                // sp is the projected point ( dx, dy, dz ) * ( ra / d )
                const d = Math.sqrt(dSq);
                const dd = rad - d;
                if (dd < data[idx] && !projectionObscured(vx, vy, vz, dx, dy, dz, rad / d)) {
                  data[idx] = dd;
                  idData[idx] = id[i];
                }
              } else if (extended) {
                const idx = off + zi;
                const d = Math.sqrt(dSq);
                const dd = rad - d;
                if (dd > data[idx] && !projectionObscured(vx, vy, vz, dx, dy, dz, rad / d)) data[idx] = dd;
              }
            }
          }
        }
      }
    }
  }

  /** The voxels in the ball of `rSq` about `vx, vy, vz` marked inside (made positive where unvisited) */
  function markInside(vx: number, vy: number, vz: number, rSq: number) {
    const r = Math.sqrt(rSq);
    const begX = Math.max(0, Math.floor(scaleFactor * (vx - r - minX)));
    const endX = Math.min(dimX, Math.ceil(scaleFactor * (vx + r - minX)) + 1);
    const begY = Math.max(0, Math.floor(scaleFactor * (vy - r - minY)));
    const endY = Math.min(dimY, Math.ceil(scaleFactor * (vy + r - minY)) + 1);
    for (let xi = begX; xi < endX; ++xi) {
      const dx = gridx[xi] - vx;
      for (let yi = begY; yi < endY; ++yi) {
        const dy = gridy[yi] - vy;
        const zzSq = rSq - dx * dx - dy * dy;
        if (zzSq <= 0) continue;
        const zz = Math.sqrt(zzSq);
        const zBeg = Math.max(0, Math.floor(scaleFactor * (vz - zz - minZ)));
        const zEnd = Math.min(dimZ, Math.ceil(scaleFactor * (vz + zz - minZ)) + 1);
        const brXY = (xi >> 3) + (yi >> 3) * bDimX;
        const lxy = (xi & 7) * sX + (yi & 7) * sY;
        for (let zi = zBeg; zi < zEnd; ) {
          const runEnd = Math.min(zEnd, (zi | zMask) + 1);
          const base = table[brXY + (zi >> zShift) * bDimXY];
          if (base < 0) {
            zi = runEnd;
            continue;
          }
          const off = base + lxy - (zi & ~zMask);
          for (; zi < runEnd; ++zi) {
            const dz = gridz[zi] - vz;
            if (dx * dx + dy * dy + dz * dz < rSq) {
              const idx = off + zi;
              if (data[idx] < 0.0) data[idx] *= -1;
            }
          }
        }
      }
    }
  }

  async function projectPoints() {
    for (let i = 0; i < n; i += updateChunk) {
      projectPointsRange(i, Math.min(i + updateChunk, n));

      if (ctx.shouldUpdate) {
        await ctx.update({ message: 'projecting points', current: i, max: n });
      }
    }
  }

  /**
   * The arcs found: a, b, idA, idB (`arcIndices`), start angle, span (`arcAngles`; sized by the atoms in
   * `projectCircles`). Indices apart from the angles: 32 B an arc, not 48 as all in f64
   */
  let arcIndices = new Int32Array(0);
  let arcAngles = new Float64Array(0);
  let arcCount = 0;
  /**
   * The SAS intersection points found: direction in their circle's frame (x, y: `pointDirs`), a, b, k, idA, idB, idK
   * (`pointIndices`): 40 B a point, not 64
   */
  let pointIndices = new Int32Array(0);
  let pointDirs = new Float64Array(0);
  let pointCount = 0;
  /**
   * Atoms with an exposed arc, and atoms with a circle (a neighbour neither inside nor holding them), by resolved index
   * less the first (`indexBase`): a unit's span of the model's atoms, not all of them
   */
  let exposed = new Uint8Array(0);
  let hasCircle = new Uint8Array(0);

  function recordArc(a: number, b: number, idA: number, idB: number, t0: number, span: number) {
    if (2 * (arcCount + 1) > arcAngles.length) {
      const indices = new Int32Array(2 * arcIndices.length);
      indices.set(arcIndices);
      arcIndices = indices;
      const angles = new Float64Array(2 * arcAngles.length);
      angles.set(arcAngles);
      arcAngles = angles;
    }
    const o = 4 * arcCount;
    arcIndices[o] = a;
    arcIndices[o + 1] = b;
    arcIndices[o + 2] = idA;
    arcIndices[o + 3] = idB;
    arcAngles[2 * arcCount] = t0;
    arcAngles[2 * arcCount + 1] = span;
    ++arcCount;
    exposed[a - indexBase] = 1;
    exposed[b - indexBase] = 1;
  }

  function recordPoint(dx: number, dy: number, a: number, b: number, k: number, idA: number, idB: number, idK: number) {
    if (2 * (pointCount + 1) > pointDirs.length) {
      const indices = new Int32Array(2 * pointIndices.length);
      indices.set(pointIndices);
      pointIndices = indices;
      const dirs = new Float64Array(2 * pointDirs.length);
      dirs.set(pointDirs);
      pointDirs = dirs;
    }
    const o = 6 * pointCount;
    pointIndices[o] = a;
    pointIndices[o + 1] = b;
    pointIndices[o + 2] = k;
    pointIndices[o + 3] = idA;
    pointIndices[o + 4] = idB;
    pointIndices[o + 5] = idK;
    pointDirs[2 * pointCount] = dx;
    pointDirs[2 * pointCount + 1] = dy;
    ++pointCount;
  }

  function projectCirclesRange(begI: number, endI: number) {
    for (let i = begI; i < endI; ++i) {
      const k = OrderedSet.getAt(indices, i);
      lookup3d.find(px[k], py[k], pz[k], radius[k]);
      loadNeighbours(k);
      const idK = id[i];
      for (let j = 0; j < nbCount; ++j) {
        const l = nbIndex[j];
        if (k < l) projectCircle(k, l, idK, id[nbOrdinal[j]]);
      }
    }
  }

  // The circle pass: per circle of SAS spheres `a < b`, the angular intervals its other neighbours cover; the gaps
  // between them are its exposed arcs, their ends the exposed SAS intersection points (the concave patches' probe
  // centres). A neighbour containing the whole circle buries it.

  /** Is angle `t` within the arc from `t0` of length `span` (radians, `span` in [0, 2π])? */
  function inArc(t: number, t0: number, span: number) {
    let d = (t - t0) % TwoPi;
    if (d < 0) d += TwoPi;
    return d <= span;
  }

  // circle frame of the current pair (`circleFrame`), shared with the scatter helpers
  let crcSq = 0;
  let cmx = 0,
    cmy = 0,
    cmz = 0,
    cux = 0,
    cuy = 0,
    cuz = 0,
    c1x = 0,
    c1y = 0,
    c1z = 0,
    c2x = 0,
    c2y = 0,
    c2z = 0,
    crc = 0;

  /** Voxel range of `[lo, hi]` along one axis, as `[beg, end)` into `out` */
  function axisRange(lo: number, hi: number, min: number, dim: number, out: Int32Array, o: number) {
    out[o] = Math.max(0, Math.floor(scaleFactor * (lo - min)));
    out[o + 1] = Math.min(dim, Math.ceil(scaleFactor * (hi - min)) + 1);
  }
  const range = new Int32Array(6);

  /**
   * The extent of the arc `t0 .. t0 + span` of the current circle along an axis whose components in the frame are
   * `ex` (along e1) and `ey` (along e2): `[lo, hi]` relative to the centre
   */
  function arcExtent(ex: number, ey: number, t0: number, span: number, out: Float64Array) {
    const a0 = crc * (Math.cos(t0) * ex + Math.sin(t0) * ey);
    const a1 = crc * (Math.cos(t0 + span) * ex + Math.sin(t0 + span) * ey);
    let lo = Math.min(a0, a1),
      hi = Math.max(a0, a1);
    const amp = crc * Math.sqrt(ex * ex + ey * ey);
    if (amp > 0) {
      const psi = Math.atan2(ey, ex);
      if (inArc(psi, t0, span)) hi = amp;
      if (inArc(psi + Math.PI, t0, span)) lo = -amp;
    }
    out[0] = lo;
    out[1] = hi;
  }
  const extent = new Float64Array(2);

  /** Write the distance to the arc `t0 .. t0 + span` of the current circle into the voxels within `tube` of it */
  function scatterArc(t0: number, span: number, idA: number, idB: number) {
    // the in-arc test by 2d cross products with the end directions: no angle per voxel
    const full = span >= TwoPi;
    const s0x = Math.cos(t0),
      s0y = Math.sin(t0),
      s1x = Math.cos(t0 + span),
      s1y = Math.sin(t0 + span);
    const small = span <= Math.PI;

    arcExtent(c1x, c2x, t0, span, extent);
    axisRange(cmx + extent[0] - tube, cmx + extent[1] + tube, minX, dimX, range, 0);
    arcExtent(c1y, c2y, t0, span, extent);
    axisRange(cmy + extent[0] - tube, cmy + extent[1] + tube, minY, dimY, range, 2);
    arcExtent(c1z, c2z, t0, span, extent);
    axisRange(cmz + extent[0] - tube, cmz + extent[1] + tube, minZ, dimZ, range, 4);
    // the frame and the grid as locals: closure variables are reloaded from their context in the loops
    const rc = crc,
      mx = cmx,
      my = cmy,
      mz = cmz,
      ux = cux,
      uy = cuy,
      uz = cuz,
      e1x = c1x,
      e1y = c1y,
      e1z = c1z,
      e2x = c2x,
      e2y = c2y,
      e2z = c2z;
    const field = data,
      ids = idData,
      gx = gridx,
      gy = gridy,
      gz = gridz,
      sc = scaleFactor,
      z0 = minZ,
      tb = tube,
      tb3 = table,
      bx = bDimX,
      bz3 = bDimXY,
      zs = zShift,
      zm = zMask,
      su = sX,
      sv = sY;
    const outer = crc + tube;
    const rcSq = crc * crc;
    const outerSq = outer * outer;

    for (let xi = range[0]; xi < range[1]; ++xi) {
      const wx = gx[xi] - mx;
      for (let yi = range[2]; yi < range[3]; ++yi) {
        const wy = gy[yi] - my;
        const brXY = (xi >> 3) + (yi >> 3) * bx;
        const lxy = (xi & 7) * su + (yi & 7) * sv;
        const hxy = wx * ux + wy * uy;
        const axy = wx * e1x + wy * e1y;
        const bxy = wx * e2x + wy * e2y;
        // the row's z within the ball |w| < rc + tb and the slab |h| < tb: the voxels near the circle
        const ballSq = outerSq - wx * wx - wy * wy;
        if (ballSq <= 0) continue;
        const ball = Math.sqrt(ballSq);
        let zLo = -ball,
          zHi = ball;
        if (uz > 1e-9 || uz < -1e-9) {
          const s0 = (-tb - hxy) / uz,
            s1 = (tb - hxy) / uz;
          if (s0 < s1) {
            if (s0 > zLo) zLo = s0;
            if (s1 < zHi) zHi = s1;
          } else {
            if (s1 > zLo) zLo = s1;
            if (s0 < zHi) zHi = s0;
          }
        } else if (hxy >= tb || hxy <= -tb) continue;
        // and the cylinder ρ ≤ rc: an arc is a voxel's nearest point only in the triangle of its point and the two
        // centres (Quan & Stamm thm 4.2), all within rc of the axis; beyond it a face or a point is nearer.
        // ρ² = |w|² − h² = (1 − uz²) wz² − 2 hxy uz wz + (wx² + wy² − hxy²)
        const qa = 1 - uz * uz;
        const qb = -2 * hxy * uz;
        const qc = wx * wx + wy * wy - hxy * hxy - rcSq;
        if (qa > 1e-9) {
          const disc = qb * qb - 4 * qa * qc;
          if (disc < 0) continue;
          const sq = Math.sqrt(disc);
          const r0 = (-qb - sq) / (2 * qa),
            r1 = (-qb + sq) / (2 * qa);
          if (r0 > zLo) zLo = r0;
          if (r1 < zHi) zHi = r1;
        } else if (qc > 0) continue;
        if (zLo >= zHi) continue;
        const zBeg = Math.max(range[4], Math.floor(sc * (mz + zLo - z0))),
          zEnd = Math.min(range[5], Math.ceil(sc * (mz + zHi - z0)) + 1);
        for (let zi = zBeg; zi < zEnd; ) {
          const runEnd = Math.min(zEnd, (zi | zm) + 1);
          const base = tb3[brXY + (zi >> zs) * bz3];
          if (base < 0) {
            zi = runEnd;
            continue;
          }
          const off = base + lxy - (zi & ~zm);
          for (; zi < runEnd; ++zi) {
            const idx = off + zi;
            const current = field[idx];
            if (current <= 0.0) continue;
            const wz = gz[zi] - mz;
            const h = hxy + wz * uz;
            const hSq = h * h;
            if (hSq >= current * current) continue;
            const a = axy + wz * e1z;
            const b = bxy + wz * e2z;
            if (!full) {
              // the nearest circle point is in the direction (a, b): is it on the arc? (before the square root)
              const c0 = s0x * b - s0y * a;
              const c1 = a * s1y - b * s1x;
              if (small ? c0 < 0 || c1 < 0 : c0 < 0 && c1 < 0) continue;
            }
            const rho = Math.sqrt(a * a + b * b);
            const dr = rho - rc;
            const dSq = hSq + dr * dr;
            if (dSq >= current * current) continue;
            field[idx] = Math.sqrt(dSq);
            ids[idx] = h > 0 ? idB : idA;
          }
        }
      }
    }
  }

  /**
   * Write the distance to the exposed SAS intersection point of atoms `a`, `b`, `k` into the voxels within `tube` of
   * it; `dirX`, `dirY` its direction from the centre of the current circle, in the circle's frame
   */
  function scatterVertex(
    dirX: number,
    dirY: number,
    a: number,
    b: number,
    k: number,
    idA: number,
    idB: number,
    idK: number,
  ) {
    const ct = dirX * crc,
      st = dirY * crc;
    const vx = cmx + ct * c1x + st * c2x;
    const vy = cmy + ct * c1y + st * c2y;
    const vz = cmz + ct * c1z + st * c2z;
    // the atom the voxel's direction from the probe centre points closest to (contact points at `R` from the probe)
    const ax = px[a] - vx,
      ay = py[a] - vy,
      az = pz[a] - vz,
      ra = 1 / radius[a];
    const bx = px[b] - vx,
      by = py[b] - vy,
      bz = pz[b] - vz,
      rb = 1 / radius[b];
    const kx = px[k] - vx,
      ky = py[k] - vy,
      kz = pz[k] - vz,
      rk = 1 / radius[k];

    axisRange(vx - tube, vx + tube, minX, dimX, range, 0);
    axisRange(vy - tube, vy + tube, minY, dimY, range, 2);
    axisRange(vz - tube, vz + tube, minZ, dimZ, range, 4);

    for (let xi = range[0]; xi < range[1]; ++xi) {
      const dx = gridx[xi] - vx;
      for (let yi = range[2]; yi < range[3]; ++yi) {
        const dy = gridy[yi] - vy;
        const dxySq = dx * dx + dy * dy;
        const brXY = (xi >> 3) + (yi >> 3) * bDimX;
        const lxy = (xi & 7) * sX + (yi & 7) * sY;
        const ballSq = tubeSq - dxySq;
        if (ballSq <= 0) continue;
        const ball = Math.sqrt(ballSq);
        const zBeg = Math.max(range[4], Math.floor(scaleFactor * (vz - ball - minZ))),
          zEnd = Math.min(range[5], Math.ceil(scaleFactor * (vz + ball - minZ)) + 1);
        for (let zi = zBeg; zi < zEnd; ) {
          const runEnd = Math.min(zEnd, (zi | zMask) + 1);
          const base = table[brXY + (zi >> zShift) * bDimXY];
          if (base < 0) {
            zi = runEnd;
            continue;
          }
          const off = base + lxy - (zi & ~zMask);
          for (; zi < runEnd; ++zi) {
            const idx = off + zi;
            const current = data[idx];
            if (current <= 0.0) continue;
            const dz = gridz[zi] - vz;
            const dSq = dxySq + dz * dz;
            if (dSq >= current * current) continue;
            data[idx] = Math.sqrt(dSq);
            const da = (dx * ax + dy * ay + dz * az) * ra;
            const db = (dx * bx + dy * by + dz * bz) * rb;
            const dk = (dx * kx + dy * ky + dz * kz) * rk;
            idData[idx] = da >= db ? (da >= dk ? idA : idK) : db >= dk ? idB : idK;
          }
        }
      }
    }
  }

  /** Slot of the neighbour that buried the last circle, reset with the neighbours */
  let lastBury = -1;
  /**
   * Where the last circle of the atom was found covered: with many neighbours (large probes) the next circle's are
   * visited from shortly before it (`CoverBack`), the neighbours that closed the last circle (the lists are in spatial
   * order, an atom's circles near each other) closing it sooner. 7qpd at 0.5 Å: the classification 1.4 → 0.85 s at
   * 3 Å, 5.1 → 2.1 s at 5 Å; none at 1.4 Å (about 42 neighbours, the list's own order as good)
   */
  let lastCover = 0;

  /** Does neighbour slot `j` contain the whole current circle (its axis, centre and radius set)? */
  function buries(j: number) {
    const wx = nbX[j] - cmx,
      wy = nbY[j] - cmy,
      wz = nbZ[j] - cmz;
    const h = wx * cux + wy * cuy + wz * cuz;
    const hSq = h * h;
    const rhoSq = wx * wx + wy * wy + wz * wz - hSq;
    const far = (rhoSq > 0 ? Math.sqrt(rhoSq) : 0) + crc;
    return hSq + far * far < nbRSq[j];
  }

  /**
   * The circle of the SAS spheres of `a` and `b` (resolved indices) as the current frame: centre, axis, radius (and its
   * square), and e1, e2 (e1 perpendicular to the axis, from the axis of its smallest component); false where there is
   * no circle (one sphere inside the other, or touching)
   */
  function circleFrame(a: number, b: number) {
    const rA = radius[a];
    const rB = radius[b];
    const dx = px[b] - px[a];
    const dy = py[b] - py[a];
    const dz = pz[b] - pz[a];
    const dSq = dx * dx + dy * dy + dz * dz;
    const d = Math.sqrt(dSq);
    if (d === 0) return false;
    const dmp = (rA * rA + dSq - rB * rB) / (2 * d);
    const rcSq = rA * rA - dmp * dmp;
    if (!(rcSq > 0)) return false;
    crcSq = rcSq;
    crc = Math.sqrt(rcSq);
    cux = dx / d;
    cuy = dy / d;
    cuz = dz / d;
    cmx = px[a] + cux * dmp;
    cmy = py[a] + cuy * dmp;
    cmz = pz[a] + cuz * dmp;
    const aux = Math.abs(cux),
      auy = Math.abs(cuy),
      auz = Math.abs(cuz);
    if (aux <= auy && aux <= auz) {
      c1x = 0;
      c1y = cuz;
      c1z = -cuy;
    } else if (auy <= auz) {
      c1x = -cuz;
      c1y = 0;
      c1z = cux;
    } else {
      c1x = cuy;
      c1y = -cux;
      c1z = 0;
    }
    const l1 = 1 / Math.sqrt(c1x * c1x + c1y * c1y + c1z * c1z);
    c1x *= l1;
    c1y *= l1;
    c1z *= l1;
    c2x = cuy * c1z - cuz * c1y;
    c2y = cuz * c1x - cux * c1z;
    c2z = cux * c1y - cuy * c1x;
    return true;
  }

  /**
   * `a < b` resolved indices, the neighbours of `a` loaded: the circle's exposed arcs and SAS intersection points
   * recorded (`recordArc`, `recordPoint`), written after the atom pass (`writeCircles`)
   */
  function projectCircle(a: number, b: number, idA: number, idB: number) {
    if (!circleFrame(a, b)) return;
    hasCircle[a - indexBase] = 1;
    hasCircle[b - indexBase] = 1;
    const rB = radius[b];
    const rcSq = crcSq;

    // phase 1, axis and centre only: is the circle buried (the last burying neighbour first, it often buries the
    // next circle of the same atom too), and which neighbours meet it
    const bx = px[b],
      by = py[b],
      bz = pz[b];
    // not against b or a twin of it, as the loop below (`isTwin`): the circle lies on the twin's sphere, so rounding
    // decided whether it was buried
    if (
      lastBury >= 0 &&
      nbIndex[lastBury] !== b &&
      !isTwin(nbX[lastBury] - bx, nbY[lastBury] - by, nbZ[lastBury] - bz, nbR[lastBury] - rB) &&
      buries(lastBury)
    ) {
      return;
    }
    segments = 0;
    let count = 0;
    const startAt = nbCount < CoverFromNeighbours ? 0 : Math.max(0, lastCover - CoverBack);
    // from `startAt` to the end, then from 0 (two plain ranges: no index arithmetic in the loop)
    for (let range = 0; range < 2; ++range) {
      const from = range === 0 ? startAt : 0;
      const to = range === 0 ? nbCount : startAt;
      for (let j = from; j < to; ++j) {
        if (nbIndex[j] === b) continue;
        // a twin of b holds the whole circle on its sphere (as a twin of a, never a neighbour, would)
        if (isTwin(nbX[j] - bx, nbY[j] - by, nbZ[j] - bz, nbR[j] - rB)) continue;
        const wx = nbX[j] - cmx,
          wy = nbY[j] - cmy,
          wz = nbZ[j] - cmz;
        const wSq = wx * wx + wy * wy + wz * wz;
        const reach = crc + nbR[j];
        if (wSq >= reach * reach) continue; // too far from the circle's centre to reach it
        const h = wx * cux + wy * cuy + wz * cuz;
        const hSq = h * h;
        const rkSq = nbRSq[j];
        if (hSq >= rkSq) continue; // the circle's plane out of reach
        const rhoSq = wSq - hSq;
        const rho = rhoSq > 0 ? Math.sqrt(rhoSq) : 0;
        const far = rho + crc;
        if (hSq + far * far < rkSq) {
          lastBury = j;
          return;
        }
        const near = rho - crc;
        if (hSq + near * near >= rkSq) continue; // misses the circle

        // the interval it covers, its ends as unit vectors in the frame (no trigonometry: most circles are covered all
        // round), as a pseudo-angle in [0, 4)
        const A = wx * c1x + wy * c1y + wz * c1z;
        const B = wx * c2x + wy * c2y + wz * c2z;
        const pSq = A * A + B * B;
        const p = Math.sqrt(pSq);
        // |p(θ) − c_k|² = rc² + |w|² − 2 rc ρ cos(θ − φ) < R_k²  ⇔  cos(θ − φ) > c = cos α
        let c = (rcSq + hSq + pSq - rkSq) / (2 * crc * p);
        c = c < -1 ? -1 : c > 1 ? 1 : c;
        const sa = Math.sqrt(1 - c * c);
        const fx = A / p,
          fy = B / p;
        // start: φ − α, end: φ + α
        const sx = fx * c + fy * sa,
          sy = fy * c - fx * sa;
        const ex = fx * c - fy * sa,
          ey = fy * c + fx * sa;
        const ps = pseudoAngle(sx, sy);
        const len = intervalLength(ps, pseudoAngle(ex, ey), c);
        // a sliver whose ends round onto each other covers nothing
        if (len <= 0) continue;
        ivSx[count] = sx;
        ivSy[count] = sy;
        ivEx[count] = ex;
        ivEy[count] = ey;
        ivK[count] = nbIndex[j];
        ivO[count] = nbOrdinal[j];
        // folded in, cut at 4
        const pe = ps + len;
        if (pe > 4) {
          insertSegment(ps, 4, count, -1);
          insertSegment(0, pe - 4, -1, count);
        } else {
          insertSegment(ps, pe, count, count);
        }
        ++count;
        // covered all round: buried
        if (segments === 1 && segStart[0] <= 0 && segEnd[0] >= 4) {
          lastCover = j;
          return;
        }
      }
    }

    if (count === 0) {
      recordArc(a, b, idA, idB, 0, TwoPi);
      return;
    }

    // the gaps between the segments, the last wrapping to the first: an exposed arc from a segment's end to the next
    // one's start, its ends the exposed SAS intersection points
    const last = segments - 1;
    for (let n = 0; n < segments; ++n) {
      const next = n === last ? 0 : n + 1;
      const g0 = segEnd[n];
      const g1 = n === last ? segStart[next] + 4 : segStart[next];
      // the wrap joined where the last segment reaches 4 and the first starts at 0 (an interval cut there)
      if (g1 <= g0) continue;
      const e0 = segEndIv[n],
        e1 = segStartIv[next];
      const x0 = ivEx[e0],
        y0 = ivEy[e0],
        x1 = ivSx[e1],
        y1 = ivSy[e1];
      const t0 = Math.atan2(y0, x0);
      let span = Math.atan2(y1, x1) - t0;
      if (span < 0) span += TwoPi;
      // a sliver the pseudo-angles see open but the angles round shut
      if (g1 - g0 < 1e-3 && span > Math.PI) span = 0;
      recordArc(a, b, idA, idB, t0, span);
      // each exposed point once: from the circle of its two lowest atoms
      const k0 = ivK[e0];
      if (k0 > b) recordPoint(x0, y0, a, b, k0, idA, idB, id[ivO[e0]]);
      const k1 = ivK[e1];
      if (k1 > b) recordPoint(x1, y1, a, b, k1, idA, idB, id[ivO[e1]]);
    }
  }

  async function projectCircles() {
    exposed = new Uint8Array(OrderedSet.end(indices) - indexBase);
    hasCircle = new Uint8Array(OrderedSet.end(indices) - indexBase);
    // a few arcs and points an atom, grown as needed: a small unit's lists small
    const listCapacity = Math.min(1024, 8 * n + 8);
    arcIndices = new Int32Array(4 * listCapacity);
    arcAngles = new Float64Array(2 * listCapacity);
    pointIndices = new Int32Array(6 * listCapacity);
    pointDirs = new Float64Array(2 * listCapacity);
    for (let i = 0; i < n; i += updateChunk) {
      projectCirclesRange(i, Math.min(i + updateChunk, n));

      if (ctx.shouldUpdate) {
        await ctx.update({ message: 'finding circles', current: i, max: n });
      }
    }
  }

  /** The recorded arcs and points into the voxels within `tube` of them, each in its circle's frame again */
  async function writeCircles() {
    const total = arcCount + pointCount;
    const chunk = Math.max(1, 4 * updateChunk);
    for (let i = 0; i < total; i += chunk) {
      for (let j = i, jl = Math.min(total, i + chunk); j < jl; ++j) {
        if (j < arcCount) {
          const o = 4 * j;
          if (circleFrame(arcIndices[o], arcIndices[o + 1])) {
            scatterArc(arcAngles[2 * j], arcAngles[2 * j + 1], arcIndices[o + 2], arcIndices[o + 3]);
          }
        } else {
          const p = j - arcCount;
          const o = 6 * p;
          if (circleFrame(pointIndices[o], pointIndices[o + 1])) {
            scatterVertex(
              pointDirs[2 * p],
              pointDirs[2 * p + 1],
              pointIndices[o],
              pointIndices[o + 1],
              pointIndices[o + 2],
              pointIndices[o + 3],
              pointIndices[o + 4],
              pointIndices[o + 5],
            );
          }
        }
      }
      if (ctx.shouldUpdate) {
        await ctx.update({ message: 'projecting circles', current: i, max: total });
      }
    }
  }

  const { resolution, probeRadius } = props;
  const scaleFactor = 1 / resolution;
  /**
   * How far from an arc or an exposed point the exact field is written: the iso level and two cells. The surface is
   * within a cell of the corners of the edges it crosses, and the marching cubes' normals are central differences at
   * those corners, a cell further: the distance changes by at most a cell between neighbouring voxels, so all they read
   * is within it (one cell gave the values, but the unvisited value beyond it spoilt the normals)
   */
  const tube = probeRadius + resolution * 2.001;
  const tubeSq = tube * tube;
  const ngPoints = probeRadius < resolution * 2 ? 1 : 0;

  const cellSize = Vec3.create(maxRadius, maxRadius, maxRadius);
  Vec3.scale(cellSize, cellSize, 2);
  const lookup3d = GridLookup3D(position, boundary, cellSize);
  const neighbours = lookup3d.result;
  if (box === null) box = lookup3d.boundary.box;

  const { indices, x: px, y: py, z: pz, id, radius } = position;
  const n = OrderedSet.size(indices);
  const indexBase = n > 0 ? OrderedSet.start(indices) : 0;

  const pad = maxRadius + resolution;
  const expandedBox = Box3D.expand(Box3D(), box, Vec3.create(pad, pad, pad));
  const [minX, minY, minZ] = expandedBox.min;
  const scaledBox = Box3D.scale(Box3D(), expandedBox, scaleFactor);
  const dim = Box3D.size(Vec3(), scaledBox);
  Vec3.ceil(dim, dim);

  const [dimX, dimY, dimZ] = dim;
  const iu = dimZ,
    iv = dimY,
    iuv = iu * iv;

  const space = Tensor.Space(dim, [0, 1, 2], Float32Array);

  // The cells addressed by bricks of 8³ (`FieldBricks`), the passes writing a row's z in runs within one brick
  // (`off + zi`): dense, a brick's offset into the grid's layout (`zi + yi · iu + xi · iuv`); banded
  // (`options.bricks`), only the bricks the marking keeps, each contiguous. Made after the circles (the marking needs
  // the arcs and points), as constants: the passes' loops read them from their closure (`let`s cost 6–13 % on 7qpd).
  // The runs cost nothing measurable against the plain rows (7qpd at 1, 0.5 and 0.25 Å)
  const bDimX = Math.ceil(dimX / FieldBrickSize),
    bDimY = Math.ceil(dimY / FieldBrickSize),
    bDimZ = Math.ceil(dimZ / FieldBrickSize);
  const bDimXY = bDimX * bDimY;

  const gridx = fillGridDim(dimX, minX, resolution);
  const gridy = fillGridDim(dimY, minY, resolution);
  const gridz = fillGridDim(dimZ, minZ, resolution);

  // atoms per yield by the work an atom costs: the voxels the points loop visits plus a fixed cost (`find`, the
  // neighbour load, the circles) in voxel-visit units, which dominates at coarse resolution. `1e5 / (maxRadius⁹ · scale)`
  // gave whole structures for small radii (perf-audit-2 02/B2); voxels alone gave seconds per chunk at res 8
  // (perf-audit-3 02/B6)
  const ngAtom = Math.ceil((maxRadius + probeRadius) * scaleFactor) + ngPoints;
  const updateChunk = Math.max(1, Math.ceil(2e6 / (Math.pow(2 * ngAtom + 2, 3) + 2000)));

  // a finished calculation's neighbour arrays (all the locals above declared)
  const pooled = neighbourScratchPool.pop();
  if (pooled) useScratch(pooled);

  // the circles first: an atom with a circle but no exposed arc is buried, and the atom pass skips its faces
  await projectCircles();

  const bricks = options?.bricks ? getBricks() : undefined;
  const table = bricks ? bricks.table : getDenseTable();
  /** The strides of a cell's x and y within its brick */
  const sX = bricks ? FieldBrickSize * FieldBrickSize : iuv,
    sY = bricks ? FieldBrickSize : iu;
  /**
   * A run's bricks along z (`zi >> zShift`) and its cells' (`zi & zMask`): dense, one brick a whole row, 8 × 8 × `dimZ`
   * (runs of 8 cost 10 % there, the bricks' locality gaining nothing back)
   */
  const zShift = bricks ? 3 : 30,
    zMask = (1 << zShift) - 1;
  const cells = bricks ? FieldBrickCells * bricks.count : dimX * dimY * dimZ;
  const data = new Float32Array(cells).fill(-1001.0);
  const idData = new Float32Array(cells).fill(-1);

  await projectPoints();
  await writeCircles();
  // the last pass that reads them: kept for the next calculation where small, else left to the GC (and where one threw)
  if (scratch && scratch.capacity <= NeighbourScratchKept && neighbourScratchPool.length < NeighbourScratchPooled) {
    neighbourScratchPool.push(scratch);
  }
  scratch = undefined;

  // banded: a cell of a brick not kept reads as unvisited, never read by the marching cubes (`MarchingCubesParams`
  // `bricks`: a cell with such a corner has no surface)
  const fieldSpace = bricks ? FieldBricks.getSpace(space, bricks, -1001.0) : space;
  const idSpace = bricks ? FieldBricks.getSpace(space, bricks, -1) : space;
  const field = Tensor.create(fieldSpace, data as unknown as Tensor.Data);
  const idField = Tensor.create(idSpace, idData as unknown as Tensor.Data);

  const transform = Mat4.identity();
  Mat4.fromScaling(transform, Vec3.create(resolution, resolution, resolution));
  Mat4.setTranslation(transform, expandedBox.min);
  return { field, idField, transform, resolution, maxRadius, bricks };

  function getDenseTable() {
    const t = new Int32Array(bDimXY);
    for (let y = 0; y < bDimY; ++y) {
      for (let x = 0; x < bDimX; ++x) t[x + y * bDimX] = FieldBrickSize * (x * iuv + y * iu);
    }
    return t;
  }

  function getBricks(): FieldBricks {
    const keep = markBricks();
    const t = new Int32Array(keep.length);
    let count = 0;
    for (let b = 0, bl = keep.length; b < bl; ++b) t[b] = keep[b] ? FieldBrickCells * count++ : -1;
    return { dim: Vec3.create(bDimX, bDimY, bDimZ), table: t, count };
  }

  /**
   * The bricks the marching cubes may read (`options.bricks`): those that may hold a value of the window
   * `[r_p − 2h, r_p + 2h]` (the corners of the crossed edges and their central differences, the distance being
   * 1-Lipschitz). Each candidate marks the bricks of the test boxes (4³ cells) where its distance, at the box's centre ±
   * its half diagonal, meets the window, within the region it can be nearest in (Quan & Stamm): a face over its sphere
   * (and beyond it where the window holds negative values: `2h > r_p`), an exposed arc within the cylinder `ρ ≤ r_c`
   * between its atoms' planes (beyond its span the distance to the nearer end), an exposed point within its cone
   * through its three atoms. The field at a point of the window is the distance of a candidate whose own distance is
   * in the window there, so no brick needed is missed. As the GPU field's marking (`ses-mark-*`)
   */
  function markBricks() {
    const keep = new Uint8Array(bDimXY * bDimZ);
    const size = MarkBoxSize * resolution;
    const boxR = ((MarkBoxSize - 1) / 2) * resolution * Math.sqrt(3);
    const half = (MarkBoxSize - 1) / 2;
    const lo = probeRadius - resolution * 2.001,
      hi = tube;
    const boxX = Math.ceil(dimX / MarkBoxSize),
      boxY = Math.ceil(dimY / MarkBoxSize),
      boxZ = Math.ceil(dimZ / MarkBoxSize);
    // per box `b`, its brick's flag (`b >> 1`: two boxes a side) and centre
    const brick = (x: number, y: number, z: number) => (x >> 1) + (y >> 1) * bDimX + (z >> 1) * bDimXY;
    const centre = (b: number, min: number) => min + (b * MarkBoxSize + half) * resolution;
    const boxes = new Int32Array(6);
    /** The boxes holding cells of `[l, h]` (Å) along one axis, inclusive, into `boxes` */
    const boxRange = (l: number, h: number, min: number, count: number, o: number) => {
      boxes[o] = Math.max(0, Math.floor((l - min) / size));
      boxes[o + 1] = Math.min(count - 1, Math.floor((h - min) / size));
    };
    const inWindow = (d: number) => d + boxR >= lo && d - boxR <= hi;
    /**
     * The z range of a column narrowed to the boxes whose centres are within `[l, h]` (Å), into `zRange`: the ball or
     * slab a box must be in to pass its candidate's test (half the boxes of the candidate's cube)
     */
    const zRange = new Int32Array(2);
    const narrowZ = (l: number, h: number) => {
      zRange[0] = Math.max(boxes[4], Math.ceil((l - minZ - half * resolution) / size));
      zRange[1] = Math.min(boxes[5], Math.floor((h - minZ - half * resolution) / size));
    };

    // faces: R − |x − c| over the sphere, an atom with a circle but no exposed arc buried (no face)
    for (let i = 0; i < n; ++i) {
      const j = OrderedSet.getAt(indices, i);
      if (hasCircle[j - indexBase] && !exposed[j - indexBase]) continue;
      const cx = px[j],
        cy = py[j],
        cz = pz[j],
        r = radius[j];
      const ext = r - lo;
      const ballSq = (ext + boxR) * (ext + boxR);
      boxRange(cx - ext, cx + ext, minX, boxX, 0);
      boxRange(cy - ext, cy + ext, minY, boxY, 2);
      boxRange(cz - ext, cz + ext, minZ, boxZ, 4);
      for (let x = boxes[0]; x <= boxes[1]; ++x) {
        const dx = centre(x, minX) - cx;
        for (let y = boxes[2]; y <= boxes[3]; ++y) {
          const dy = centre(y, minY) - cy;
          const zzSq = ballSq - dx * dx - dy * dy;
          if (zzSq < 0) continue;
          const zz = Math.sqrt(zzSq);
          narrowZ(cz - zz, cz + zz);
          for (let z = zRange[0]; z <= zRange[1]; ++z) {
            const b = brick(x, y, z);
            if (keep[b]) continue;
            const dz = centre(z, minZ) - cz;
            if (inWindow(r - Math.sqrt(dx * dx + dy * dy + dz * dz))) keep[b] = 1;
          }
        }
      }
    }

    // exposed arcs: the distance to the arc within the cylinder between the atoms' planes, beyond its span to the
    // nearer end (the in-arc test as `scatterArc`'s)
    for (let i = 0; i < arcCount; ++i) {
      const o = 4 * i;
      const a = arcIndices[o],
        b = arcIndices[o + 1];
      if (!circleFrame(a, b)) continue;
      const t0 = arcAngles[2 * i],
        span = arcAngles[2 * i + 1];
      const full = span >= TwoPi,
        small = span <= Math.PI;
      const s0x = Math.cos(t0),
        s0y = Math.sin(t0),
        s1x = Math.cos(t0 + span),
        s1y = Math.sin(t0 + span);
      const p0x = cmx + crc * (s0x * c1x + s0y * c2x),
        p0y = cmy + crc * (s0x * c1y + s0y * c2y),
        p0z = cmz + crc * (s0x * c1z + s0y * c2z);
      const p1x = cmx + crc * (s1x * c1x + s1y * c2x),
        p1y = cmy + crc * (s1x * c1y + s1y * c2y),
        p1z = cmz + crc * (s1x * c1z + s1y * c2z);
      const ha = (px[a] - cmx) * cux + (py[a] - cmy) * cuy + (pz[a] - cmz) * cuz;
      const hb = (px[b] - cmx) * cux + (py[b] - cmy) * cuy + (pz[b] - cmz) * cuz;
      const hMin = Math.min(ha, hb) - boxR,
        hMax = Math.max(ha, hb) + boxR;
      // and |h| ≤ the window and the box: the distance to the arc or its ends is at least |h|
      const slab = hi + boxR;
      const hLo = Math.max(hMin, -slab),
        hHi = Math.min(hMax, slab);
      if (hLo > hHi) continue;
      const ex = crc * Math.sqrt(Math.max(0, 1 - cux * cux)) + hi,
        ey = crc * Math.sqrt(Math.max(0, 1 - cuy * cuy)) + hi,
        ez = crc * Math.sqrt(Math.max(0, 1 - cuz * cuz)) + hi;
      boxRange(cmx - ex, cmx + ex, minX, boxX, 0);
      boxRange(cmy - ey, cmy + ey, minY, boxY, 2);
      boxRange(cmz - ez, cmz + ez, minZ, boxZ, 4);
      for (let x = boxes[0]; x <= boxes[1]; ++x) {
        const qx = centre(x, minX);
        for (let y = boxes[2]; y <= boxes[3]; ++y) {
          const qy = centre(y, minY);
          const hxy = (qx - cmx) * cux + (qy - cmy) * cuy;
          if (cuz > 1e-9 || cuz < -1e-9) {
            const z0 = cmz + (hLo - hxy) / cuz,
              z1 = cmz + (hHi - hxy) / cuz;
            if (z0 < z1) narrowZ(z0, z1);
            else narrowZ(z1, z0);
          } else if (hxy < hLo || hxy > hHi) {
            continue;
          } else {
            zRange[0] = boxes[4];
            zRange[1] = boxes[5];
          }
          for (let z = zRange[0]; z <= zRange[1]; ++z) {
            const k = brick(x, y, z);
            if (keep[k]) continue;
            const qz = centre(z, minZ);
            const wx = qx - cmx,
              wy = qy - cmy,
              wz = qz - cmz;
            const h = wx * cux + wy * cuy + wz * cuz;
            if (h < hMin || h > hMax) continue;
            const fa = wx * c1x + wy * c1y + wz * c1z,
              fb = wx * c2x + wy * c2y + wz * c2z;
            const rho = Math.sqrt(fa * fa + fb * fb);
            if (rho > crc + boxR) continue;
            let d = Math.sqrt(h * h + (rho - crc) * (rho - crc));
            if (!full) {
              const e0 = s0x * fb - s0y * fa;
              const e1 = fa * s1y - fb * s1x;
              if (small ? e0 < 0 || e1 < 0 : e0 < 0 && e1 < 0) {
                const d0 = Math.hypot(qx - p0x, qy - p0y, qz - p0z);
                const d1 = Math.hypot(qx - p1x, qy - p1y, qz - p1z);
                d = d0 < d1 ? d0 : d1;
              }
            }
            if (inWindow(d)) keep[k] = 1;
          }
        }
      }
    }

    // exposed points: the distance to the point within its cone through its three atoms
    const normals = new Float64Array(9);
    /** The normal of the cone's face spanned by `u` and `v`, towards `w`, into `normals` at `o`; none (0) if parallel */
    const coneNormal = (
      ux: number,
      uy: number,
      uz: number,
      vx: number,
      vy: number,
      vz: number,
      wx: number,
      wy: number,
      wz: number,
      o: number,
    ) => {
      let nx = uy * vz - uz * vy,
        ny = uz * vx - ux * vz,
        nz = ux * vy - uy * vx;
      const l = Math.sqrt(nx * nx + ny * ny + nz * nz);
      if (l < 1e-6) {
        nx = ny = nz = 0;
      } else {
        const s = (nx * wx + ny * wy + nz * wz < 0 ? -1 : 1) / l;
        nx *= s;
        ny *= s;
        nz *= s;
      }
      normals[o] = nx;
      normals[o + 1] = ny;
      normals[o + 2] = nz;
    };
    const pointBallSq = (hi + boxR) * (hi + boxR);
    for (let i = 0; i < pointCount; ++i) {
      const o = 6 * i;
      const a = pointIndices[o],
        b = pointIndices[o + 1],
        k = pointIndices[o + 2];
      if (!circleFrame(a, b)) continue;
      const ct = pointDirs[2 * i] * crc,
        st = pointDirs[2 * i + 1] * crc;
      const vx = cmx + ct * c1x + st * c2x,
        vy = cmy + ct * c1y + st * c2y,
        vz = cmz + ct * c1z + st * c2z;
      const ax = px[a] - vx,
        ay = py[a] - vy,
        az = pz[a] - vz;
      const bx = px[b] - vx,
        by = py[b] - vy,
        bz = pz[b] - vz;
      const kx = px[k] - vx,
        ky = py[k] - vy,
        kz = pz[k] - vz;
      coneNormal(ax, ay, az, bx, by, bz, kx, ky, kz, 0);
      coneNormal(bx, by, bz, kx, ky, kz, ax, ay, az, 3);
      coneNormal(kx, ky, kz, ax, ay, az, bx, by, bz, 6);
      boxRange(vx - hi, vx + hi, minX, boxX, 0);
      boxRange(vy - hi, vy + hi, minY, boxY, 2);
      boxRange(vz - hi, vz + hi, minZ, boxZ, 4);
      for (let x = boxes[0]; x <= boxes[1]; ++x) {
        const dx = centre(x, minX) - vx;
        for (let y = boxes[2]; y <= boxes[3]; ++y) {
          const dy = centre(y, minY) - vy;
          const zzSq = pointBallSq - dx * dx - dy * dy;
          if (zzSq < 0) continue;
          const zz = Math.sqrt(zzSq);
          narrowZ(vz - zz, vz + zz);
          for (let z = zRange[0]; z <= zRange[1]; ++z) {
            const q = brick(x, y, z);
            if (keep[q]) continue;
            const dz = centre(z, minZ) - vz;
            if (
              dx * normals[0] + dy * normals[1] + dz * normals[2] < -boxR ||
              dx * normals[3] + dy * normals[4] + dz * normals[5] < -boxR ||
              dx * normals[6] + dy * normals[7] + dz * normals[8] < -boxR
            ) {
              continue;
            }
            if (inWindow(Math.sqrt(dx * dx + dy * dy + dz * dz))) keep[q] = 1;
          }
        }
      }
    }
    return keep;
  }
}
