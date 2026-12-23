/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { PrincipalAxes } from '@molstar/core/math/linear-algebra/matrix/principal-axes';
import { TubeFarShift, TubeFarStride, TubeHidden, TubeOctahedron } from '@molstar/graphics/gl/quad-indices';

// One octahedron of a whole tube (the level after the far level's strips, of 6 vertices whatever the tube's points): a
// control point of its own, the first, so a draw of one item from the tube's first vertex is it, hidden in the grids
// and the strips. Its 12 floats as any point's: the center and group; a half axis' direction and length; the second's
// length, the code, the third's length, and the second's angle about the first (`getTubeOctahedronFrame`).

/** The directions across `a` (unit) the second axis' angle is from: the first and the one a quarter on */
export function getTubeOctahedronFrame(a: Vec3): readonly [Vec3, Vec3] {
  // as the vertex stage does (`tubes.wgsl.ts`): across x, or y where the axis is near x
  const across = Vec3.create(Math.abs(a[0]) > 0.9 ? 0 : 1, Math.abs(a[0]) > 0.9 ? 1 : 0, 0);
  const u = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), a, across));
  return [u, Vec3.cross(Vec3(), a, u)];
}

/**
 * The mean area a body of the half axes `a`, `b`, `c` covers over all directions (a convex body's: a quarter of its
 * surface): an ellipsoid's (Thomsen's approximation) and an octahedron's
 */
const getEllipsoidCover = (a: number, b: number, c: number) =>
  Math.PI * (((a * b) ** 1.6075 + (b * c) ** 1.6075 + (c * a) ** 1.6075) / 3) ** (1 / 1.6075);
const getOctahedronCover = (a: number, b: number, c: number) => Math.sqrt((a * b) ** 2 + (b * c) ** 2 + (c * a) ** 2);

/**
 * The octahedron of the `count` points of `data` after the first (`stride` floats each) into the first: on the points'
 * principal axes, out by their profiles, of the area the strips it replaces cover where it starts. `pixel` (Å a pixel
 * covers there): a strip is a pixel wide at least. Strips crossing at random cover `1 - exp(-s)` of their outline, `s`
 * their areas' sum over the outline's. Why not the outline's whole: a cartoon's is mostly empty, and its copies would
 * grow where the level changes
 */
export function writeTubeOctahedron(data: Float32Array, count: number, stride: number, group: number, pixel: number) {
  const words = new Int32Array(data.buffer, data.byteOffset, data.length);
  const positions = new Float32Array(count * 3);
  const p = Vec3();
  const q = Vec3();
  let half = 0;
  let strips = 0;
  for (let i = 0; i < count; ++i) {
    const o = (i + 1) * stride;
    Vec3.toArray(Vec3.fromArray(p, data, o), positions, i * 3);
    const width = data[o + 7] + data[o + 8];
    half += width / 2;
    // the strip from this point (the stride's, `TubeFarItems`)
    const ahead = (data[o + 9] >> (TubeFarShift + 2)) & 7;
    if (((data[o + 9] >> TubeFarShift) & (TubeFarStride - 1)) !== 0 || ahead === 0) continue;
    const length = Vec3.distance(p, Vec3.fromArray(q, data, o + ahead * stride));
    // a line's mean length over all directions
    strips += (Math.PI / 4) * length * Math.max(width, pixel);
  }
  const radius = count > 0 ? half / count : 1;

  // the principal axes' directions, each across those before it where it has no length (points in a plane or a line)
  const box = count > 2 ? PrincipalAxes.ofPositions(positions).boxAxes : undefined;
  const dirs = box ? [box.dirA, box.dirB, box.dirC] : [];
  const first = dirs.find((d) => Vec3.isFinite(d) && Vec3.magnitude(d) > 1e-3);
  const a = first ? Vec3.normalize(Vec3(), first) : Vec3.create(1, 0, 0);
  const [u, v] = getTubeOctahedronFrame(a);
  const second = dirs.find((d) => Vec3.isFinite(d) && Vec3.magnitude(d) > 1e-3 && Math.abs(Vec3.dot(d, a)) < 1e-3);
  const angle = second ? Math.atan2(Vec3.dot(second, v), Vec3.dot(second, u)) : 0;
  const b = Vec3.scaleAndAdd(Vec3(), Vec3.scale(Vec3(), u, Math.cos(angle)), v, Math.sin(angle));
  const c = Vec3.cross(Vec3(), a, b);

  const center = Vec3();
  const halves = [a, b, c].map((d) => {
    let min = Infinity;
    let max = -Infinity;
    for (let i = 0; i < count; ++i) {
      const t = Vec3.dot(Vec3.fromArray(p, positions, i * 3), d);
      if (t < min) min = t;
      if (t > max) max = t;
    }
    if (count === 0) min = max = 0;
    Vec3.scaleAndAdd(center, center, d, (min + max) / 2);
    return (max - min) / 2 + radius;
  }) as [number, number, number];

  const outline = getEllipsoidCover(...halves);
  const covered = strips > 0 ? outline * (1 - Math.exp(-strips / outline)) : outline;
  const scale = Math.sqrt(covered / getOctahedronCover(...halves));

  Vec3.toArray(center, data, 0);
  words[3] = group;
  Vec3.toArray(a, data, 4);
  data[7] = halves[0] * scale;
  data[8] = halves[1] * scale;
  data[9] = TubeHidden | TubeOctahedron;
  data[10] = halves[2] * scale;
  data[11] = angle;
  return { center, reach: Math.max(...halves) * scale };
}
