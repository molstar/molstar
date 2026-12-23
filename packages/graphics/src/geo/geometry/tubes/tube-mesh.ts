/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  TubeHidden,
  TubeLevelSegments,
  TubeLinear,
  TubeProfileTurned,
  TubeRadial,
  TubeRoundCaps,
  TubeShortShift,
  TubeShortSpan,
  TubeStraightEnd,
  TubeStraightStart,
  TubeStraightStep,
} from '@molstar/graphics/gl/quad-indices';
import { TubeStride } from './tubes.js';

/** A tube's surface as triangles: what its vertex stage makes of the control points, at one grid */
export interface TubeMesh {
  readonly vertices: Float32Array;
  readonly normals: Float32Array;
  readonly indices: Uint32Array;
  /** per vertex its point's group */
  readonly groups: Uint32Array;
  /** per vertex its control point (the data vertex of colors and layers by vertex) */
  readonly points: number[];
  readonly vertexCount: number;
  readonly triangleCount: number;
}

type V3 = [number, number, number];

// vector math of its own, not `Vec3`'s: values returned (no `out` argument), so a line reads as the vertex stage's
// expression it mirrors (the tubes program's, `TubesShaderCode`); a mesh made once, not per frame
const sub = (a: V3, b: V3): V3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a: V3, b: V3): V3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const mul = (a: V3, s: number): V3 => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a: V3, b: V3) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a: V3, b: V3): V3 => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const normalize = (a: V3): V3 => mul(a, 1 / Math.max(Math.hypot(a[0], a[1], a[2]), 1e-20));
const mix = (a: number, b: number, t: number) => a + (b - a) * t;

/**
 * Vertex `around` (of `TubeRadial`, or a corner after them: `TubeCorners`) of a profile (`TubeProfile`) of half the
 * width `w` and half the height `h`
 */
function tubeSection(profile: number, around: number, w: number, h: number) {
  if (around >= TubeRadial) {
    const angle = Math.PI / 4 + (Math.PI / 2) * (around - TubeRadial);
    const sx = Math.sign(Math.cos(angle));
    const sy = Math.sign(Math.sin(angle));
    return { x: sx * w, y: sy * h, nx: sx * Math.SQRT1_2, ny: sy * Math.SQRT1_2 };
  }
  if (profile === 2) {
    const quarter = Math.floor(around / (TubeRadial / 4));
    const m = around % (TubeRadial / 4);
    const angle = (Math.PI / 2) * quarter;
    const nx = Math.round(Math.cos(angle));
    const ny = Math.round(Math.sin(angle));
    const en = Math.abs(nx * w + ny * h);
    const ea = Math.abs(-ny * w + nx * h);
    const own = m < TubeRadial / 8;
    const toCorner = own ? m / (TubeRadial / 8 - 1) : 1;
    const toSide = own ? 1 : 1 - (m - TubeRadial / 8) / (TubeRadial / 8);
    return {
      x: nx * en * toSide - ny * ea * toCorner,
      y: ny * en * toSide + nx * ea * toCorner,
      nx: own ? nx : -ny,
      ny: own ? ny : nx,
    };
  }
  if (profile === 1 && w > h) {
    const angle = ((2 * Math.PI) / TubeRadial) * (around + 0.5);
    const c = Math.cos(angle);
    const s = Math.sin(angle);
    return { x: h * c + Math.sign(c) * (w - h), y: h * s, nx: c, ny: s };
  }
  const angle = ((2 * Math.PI) / TubeRadial) * around;
  const c = Math.cos(angle);
  const s = Math.sin(angle);
  const nx = Math.max(h, 1e-6) * c;
  const ny = Math.max(w, 1e-6) * s;
  const l = Math.hypot(nx, ny);
  return { x: w * c, y: h * s, nx: nx / l, ny: ny / l };
}

/**
 * The surface of the tube of `pointCount` control points `data` (`Tubes.pointData`) at grid `level`
 * (`TubeLevelSegments`), as the vertex stage makes it (the same curve, frames, profiles, arrows, chain ends and
 * caps), for what needs triangles (an export). A span's side by smooth normals or flat as the fragment stage shades
 * it, a cap a fan of its own vertices (flat); points held for their neighbors alone are not in it, a triangle of no
 * area neither (a chain end's fold, an arrow's tip)
 */
export function createTubeMesh(data: Float32Array, pointCount: number, level: number): TubeMesh {
  const [l, r] = TubeLevelSegments[Math.max(0, Math.min(TubeLevelSegments.length - 1, level))];
  const ls = TubeLinear / l;
  const rs = TubeRadial / r;
  /** the vertex id around of a level's `b`-th: four around the corners */
  const at = (b: number) => (r === 4 ? TubeRadial + b : b * rs);
  const words = new Int32Array(data.buffer, data.byteOffset, data.length);
  const vertices: number[] = [];
  const normals: number[] = [];
  const groups: number[] = [];
  const points: number[] = [];
  const indices: number[] = [];

  const position = (i: number): V3 => [data[i * TubeStride], data[i * TubeStride + 1], data[i * TubeStride + 2]];
  const direction = (i: number): V3 => [data[i * TubeStride + 4], data[i * TubeStride + 5], data[i * TubeStride + 6]];

  for (let item = 0; item < pointCount; ++item) {
    const o = item * TubeStride;
    const code = data[o + 9];
    if ((code & TubeHidden) !== 0) continue;
    const before = code & 3;
    const after = (code >> 2) & 3;
    const startCap = (code & 16) !== 0;
    const endCap = (code & 32) !== 0;
    const width = data[o + 7];
    const height = data[o + 8];
    const arrow = data[o + 10];
    const pointTension = data[o + 11];
    const group = words[o + 3];
    const dirHere = direction(item);
    const straightStart = (code & TubeStraightStart) !== 0;
    const straightEnd = (code & TubeStraightEnd) !== 0;
    const dirNext = direction(after >= 1 && !straightEnd ? item + 1 : item);

    /** the vertex of ring `ring` (of `TubeLinear`) and `around` (of `TubeRadial`): its position, normal, tangent */
    const vertex = (ring: number, around: number) => {
      let spanT = ring / TubeLinear;
      // a round cap: the half span next to it in half its rings, the other half a quarter circle beyond its end
      let dome = 0;
      // how far into the half span next to the cap: its rings back by as much of the cap's radius
      let domeIn = 0;
      if ((code & TubeRoundCaps) !== 0 && around < TubeRadial) {
        if (endCap && spanT > 0.5) {
          const u = (spanT - 0.5) * 4;
          spanT = 0.5 + 0.5 * Math.min(u, 1);
          dome = Math.max(u - 1, 0);
          domeIn = Math.min(u, 1);
        } else if (startCap && spanT < 0.5) {
          const u = (0.5 - spanT) * 4;
          spanT = 0.5 - 0.5 * Math.min(u, 1);
          dome = -Math.max(u - 1, 0);
          domeIn = -Math.min(u, 1);
        }
      }
      let t = spanT;
      if (before === 0 && !straightStart) t = Math.max(t, 0.5);
      if (after === 0 && !straightEnd) t = Math.min(t, 0.5);
      const firstHalf = t < 0.5;
      // the half beyond the point where the trace is continued straight: of no points of its own
      const beyondStart = firstHalf && straightStart;
      const beyondEnd = !firstHalf && straightEnd;
      const ia = firstHalf && !beyondStart ? item - 1 : item;
      const shift = (code & TubeShortSpan) !== 0 ? TubeShortShift : 0.5;
      const s = firstHalf ? shift + 2 * t * (1 - shift) : (t - 0.5) * 2 * shift;
      const hasB = (firstHalf || after >= 1) && !beyondStart && !beyondEnd;
      const hasP = firstHalf ? before >= 2 : before >= 1;
      const hasN = hasB && (firstHalf ? after >= 1 : after >= 2);
      const ib = hasB ? ia + 1 : ia;
      let p0 = position(hasP ? ia - 1 : ia);
      let p1 = position(ia);
      let p2 = position(ib);
      let p3 = position(hasN ? ib + 1 : ib);
      const unit = (v: V3): V3 => (dot(v, v) > 1e-12 ? normalize(v) : [0, 0, 1]);
      if (beyondStart) {
        const d = mul(unit(sub(p1, position(item + 1))), TubeStraightStep);
        p3 = position(item + 1);
        p2 = p1;
        p1 = add(p2, d);
        p0 = add(p1, d);
      } else if (beyondEnd) {
        const d = mul(unit(sub(p1, position(item - 1))), TubeStraightStep);
        p0 = position(item - 1);
        p2 = add(p1, d);
        p3 = add(p2, d);
      } else {
        if ((data[ia * TubeStride + 9] & TubeStraightStart) !== 0) {
          p0 = add(p1, mul(unit(sub(p1, p2)), TubeStraightStep));
        }
        if ((data[ib * TubeStride + 9] & TubeStraightEnd) !== 0) {
          p3 = add(p2, mul(unit(sub(p2, p1)), TubeStraightStep));
        }
      }
      const own = firstHalf ? startCap : endCap;
      const capTension = own ? 0.5 : pointTension;
      const tension = mix(capTension, pointTension, firstHalf ? spanT : 1 - spanT);
      const sizeA = own ? width : data[ia * TubeStride + 7];
      const sizeB = own ? width : data[ib * TubeStride + 7];
      const heightA = own ? height : data[ia * TubeStride + 8];
      const heightB = own ? height : data[ib * TubeStride + 8];
      const codeA = own ? code : data[ia * TubeStride + 9];
      const codeB = own ? code : data[ib * TubeStride + 9];
      const v0 = mul(sub(p2, p0), tension);
      const v1 = mul(sub(p3, p1), tension);
      const c3 = add(add(mul(sub(p1, p2), 2), v0), v1);
      const c2 = sub(sub(mul(sub(p2, p1), 3), mul(v0, 2)), v1);
      let curve = add(p1, mul(add(v0, mul(add(c2, mul(c3, s)), s)), s));
      let tangent = add(v0, mul(add(mul(c2, 2), mul(c3, 3 * s)), s));
      const spanLength = Math.hypot(tangent[0], tangent[1], tangent[2]);
      tangent = dot(tangent, tangent) > 1e-12 ? normalize(tangent) : [0, 0, 1];
      const dirDot = Math.max(-1, Math.min(1, dot(dirHere, dirNext)));
      let across: V3 = add(mul(dirHere, 1 - t), mul(dirNext, t));
      const dirOff = sub(dirNext, mul(dirHere, dirDot));
      if (dirDot < 0.9995 && dot(dirOff, dirOff) > 1e-12) {
        const angle = Math.acos(dirDot) * t;
        across = add(mul(dirHere, Math.cos(angle)), mul(normalize(dirOff), Math.sin(angle)));
      }
      across = sub(across, mul(tangent, dot(across, tangent)));
      if (dot(across, across) < 1e-12) across = cross(tangent, Math.abs(tangent[0]) > 0.9 ? [0, 1, 0] : [1, 0, 0]);
      across = normalize(across);
      const binormal = cross(tangent, across);
      const section = (c: number, w: number, h: number) => {
        const profile = (c >> 6) & 7;
        const q = tubeSection(profile % TubeProfileTurned, around, w, h);
        const flat = around >= TubeRadial ? 2 : profile % TubeProfileTurned === 2 ? 1 : 0;
        return profile >= TubeProfileTurned ? { x: -q.y, y: q.x, nx: -q.ny, ny: q.nx, flat } : { ...q, flat };
      };
      const a = section(codeA, sizeA, heightA);
      const b = section(codeB, sizeB, heightB);
      let x = mix(a.x, b.x, s);
      let y = mix(a.y, b.y, s);
      const nl = Math.max(Math.hypot(mix(a.nx, b.nx, s), mix(a.ny, b.ny, s)), 1e-20);
      const nx = mix(a.nx, b.nx, s) / nl;
      const ny = mix(a.ny, b.ny, s) / nl;
      let normal = add(mul(across, nx), mul(binormal, ny));
      if (arrow > 0) {
        x *= arrow * (1 - spanT);
        const taper = (arrow * width) / Math.max(spanLength, 1e-6);
        normal = normalize(add(normal, mul(tangent, Math.abs(nx) * taper)));
      }
      if (domeIn !== 0) {
        const angle = (Math.abs(dome) * Math.PI) / 2;
        const axis = mul(tangent, Math.sign(domeIn));
        x *= Math.cos(angle);
        y *= Math.cos(angle);
        normal = normalize(add(mul(normal, Math.cos(angle)), mul(axis, Math.sin(angle))));
        curve = add(curve, mul(axis, 0.5 * (width + height) * (Math.sin(angle) - Math.abs(domeIn))));
      }
      if (before === 0 && spanT <= 0.5 && !straightStart) curve = sub(curve, mul(tangent, 2 * height));
      else if (after === 0 && spanT >= 0.5 && !straightEnd) curve = add(curve, mul(tangent, 2 * height));
      let at = add(add(curve, mul(across, x)), mul(binormal, y));
      if (before === 0 && after === 0) {
        // a chain of one point: a sphere of twice the height
        const polar = (Math.PI * ring) / TubeLinear;
        const azimuth =
          around >= TubeRadial
            ? Math.PI / 4 + (Math.PI / 2) * (around - TubeRadial)
            : ((2 * Math.PI) / TubeRadial) * around;
        normal = add(
          mul(tangent, -Math.cos(polar)),
          mul(add(mul(across, Math.cos(azimuth)), mul(binormal, Math.sin(azimuth))), Math.sin(polar)),
        );
        at = add(p1, mul(normal, 2 * height));
      }
      return { at, normal, tangent, curve, flat: before === 0 && after === 0 ? 0 : mix(a.flat, b.flat, s) };
    };

    const push = (at: V3, normal: V3) => {
      vertices.push(at[0], at[1], at[2]);
      normals.push(normal[0], normal[1], normal[2]);
      groups.push(group);
      points.push(item);
      return vertices.length / 3 - 1;
    };

    /**
     * A side's triangle: by its vertices' normals, or flat where they are far from its own (a profile's flat side at
     * a coarse grid, a fold), as the fragment stage shades it: `flat` by its first vertex
     */
    const triangle = (i: number, j: number, k: number, flat: number) => {
      const [a, b, c] = [i, j, k].map((v): V3 => [vertices[v * 3], vertices[v * 3 + 1], vertices[v * 3 + 2]]);
      const face = cross(sub(b, a), sub(c, a));
      if (dot(face, face) < 1e-20) return;
      const n = normalize(face);
      const limit = flat > 0.001 ? 0.9 : 0.5;
      const smooth =
        flat <= 1.5 &&
        [i, j, k].every(
          (v) => Math.abs(n[0] * normals[v * 3] + n[1] * normals[v * 3 + 1] + n[2] * normals[v * 3 + 2]) >= limit,
        );
      if (smooth) indices.push(i, j, k);
      else indices.push(push(a, n), push(b, n), push(c, n));
    };

    // the span's rings
    const base = vertices.length / 3;
    const flats: number[] = [];
    for (let a = 0; a <= l; ++a) {
      for (let b = 0; b < r; ++b) {
        const v = vertex(a * ls, at(b));
        push(v.at, v.normal);
        flats.push(v.flat);
      }
    }
    for (let a = 0; a < l; ++a) {
      for (let b = 0; b < r; ++b) {
        const v00 = base + a * r + b;
        const v01 = base + a * r + ((b + 1) % r);
        const v10 = base + (a + 1) * r + b;
        const v11 = base + (a + 1) * r + ((b + 1) % r);
        triangle(v00, v01, v10, flats[v00 - base]);
        triangle(v01, v11, v10, flats[v01 - base]);
      }
    }
    // its caps: a ring again and its middle, flat (not a chain of one point's, a sphere)
    if (before === 0 && after === 0) continue;
    for (const end of [false, true]) {
      // a round cap closes at its pole
      if ((end ? !endCap : !startCap) || ((code & TubeRoundCaps) !== 0 && r !== 4)) continue;
      const ring = end ? TubeLinear : 0;
      const middle = vertex(ring, at(0));
      const capNormal = end ? middle.tangent : mul(middle.tangent, -1);
      const center = push(middle.curve, capNormal);
      const rim = vertices.length / 3;
      for (let b = 0; b < r; ++b) push(vertex(ring, at(b)).at, capNormal);
      for (let b = 0; b < r; ++b) {
        const b1 = (b + 1) % r;
        if (end) indices.push(center, rim + b, rim + b1);
        else indices.push(center, rim + b1, rim + b);
      }
    }
  }

  return {
    vertices: Float32Array.from(vertices),
    normals: Float32Array.from(normals),
    indices: Uint32Array.from(indices),
    groups: Uint32Array.from(groups),
    points,
    vertexCount: vertices.length / 3,
    triangleCount: indices.length / 3,
  };
}
