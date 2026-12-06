/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PositionData } from './common.js';
import { Vec3 } from '../linear-algebra.js';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { BoundaryHelper } from './boundary-helper.js';
import { Box3D } from './primitives/box3d.js';
import { Sphere3D } from './primitives/sphere3d.js';

export type Boundary = { readonly box: Box3D; readonly sphere: Sphere3D };

// avoiding namespace lookup improved performance in Chrome (Aug 2020)
const v3set = Vec3.set;

const boundaryHelperCoarse = new BoundaryHelper('14');
const boundaryHelperFine = new BoundaryHelper('98');
/** The extrema of the fine helper: 49 directions, two each */
const MaxPointExtrema = 98;

function getBoundaryHelper(count: number) {
  return count > 10_000 ? boundaryHelperCoarse : boundaryHelperFine;
}

export function getFastBoundary(data: PositionData): Boundary {
  const box = Box3D.computeBounding(data);
  return { box, sphere: Sphere3D.fromBox3D(Sphere3D(), box) };
}

const p = Vec3();

export function getBoundary(data: PositionData): Boundary {
  const { x, y, z, radius, indices } = data;
  const n = OrderedSet.size(indices);

  if (n > 250_000) {
    return getFastBoundary(data);
  }
  if (n > 0 && n <= MaxPointExtrema) {
    return getPointBoundary(data, n);
  }

  const boundaryHelper = getBoundaryHelper(n);
  boundaryHelper.reset();
  for (let t = 0; t < n; t++) {
    const i = OrderedSet.getAt(indices, t);
    v3set(p, x[i], y[i], z[i]);
    boundaryHelper.includePositionRadius(p, (radius && radius[i]) || 0);
  }
  boundaryHelper.finishedIncludeStep();
  for (let t = 0; t < n; t++) {
    const i = OrderedSet.getAt(indices, t);
    v3set(p, x[i], y[i], z[i]);
    boundaryHelper.radiusPositionRadius(p, (radius && radius[i]) || 0);
  }

  const sphere = boundaryHelper.getSphere();

  return { box: boundaryHelper.getBox(), sphere };
}

/**
 * No more points than the fine helper's extrema (`n`, at least one): the box of their balls (as the helper's: its
 * directions hold the axes), the sphere about its center, the points themselves its extrema (never more extrema than
 * points) with their largest radius as `extremaRadius` (the extrema of their balls would be distinct points on each, 98
 * for 6 atoms). Without the helper's directions: per unit of a structure of many small units (chains, ligands, waters),
 * where its pass took most of a frame's boundaries
 */
function getPointBoundary(data: PositionData, n: number): Boundary {
  const { x, y, z, radius, indices } = data;
  let minX = Infinity;
  let minY = Infinity;
  let minZ = Infinity;
  let maxX = -Infinity;
  let maxY = -Infinity;
  let maxZ = -Infinity;
  let maxRadius = 0;
  const extrema: Vec3[] = [];
  for (let t = 0; t < n; t++) {
    const i = OrderedSet.getAt(indices, t);
    const r = (radius && radius[i]) || 0;
    const px = x[i];
    const py = y[i];
    const pz = z[i];
    if (px - r < minX) minX = px - r;
    if (py - r < minY) minY = py - r;
    if (pz - r < minZ) minZ = pz - r;
    if (px + r > maxX) maxX = px + r;
    if (py + r > maxY) maxY = py + r;
    if (pz + r > maxZ) maxZ = pz + r;
    if (r > maxRadius) maxRadius = r;
    extrema.push(Vec3.create(px, py, pz));
  }
  const box = Box3D.create(Vec3.create(minX, minY, minZ), Vec3.create(maxX, maxY, maxZ));
  const center = Vec3.create((minX + maxX) / 2, (minY + maxY) / 2, (minZ + maxZ) / 2);
  let radiusMax = 0;
  for (let t = 0; t < n; t++) {
    const i = OrderedSet.getAt(indices, t);
    const r = (radius && radius[i]) || 0;
    const dx = x[i] - center[0];
    const dy = y[i] - center[1];
    const dz = z[i] - center[2];
    const d = Math.sqrt(dx * dx + dy * dy + dz * dz) + r;
    if (d > radiusMax) radiusMax = d;
  }
  const sphere = Sphere3D.setExtrema(Sphere3D.create(center, radiusMax), extrema, maxRadius);
  return { box, sphere };
}
