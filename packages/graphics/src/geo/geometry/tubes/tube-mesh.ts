/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  TubeAxisAfter,
  TubeAxisBefore,
  TubeEndAfter,
  TubeHidden,
  TubeLevelSegments,
  TubeLinear,
  TubeProfileTurned,
  TubeRadial,
  TubeSideEnds,
  getTubeAround,
  TubeRoundCaps,
  TubeShortShift,
  TubeShortSpan,
  TubeStraightEnd,
  TubeStraightStart,
  TubeStraightStep,
  TubeTightTurn,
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
const unit = (v: V3): V3 => (dot(v, v) > 1e-12 ? normalize(v) : [0, 0, 1]);
const tubeAlong = (chord: V3, across: V3) => unit(sub(chord, mul(across, dot(chord, across))));
const tubeTransport = (v: V3, along: V3, to: V3) =>
  sub(v, mul(add(along, to), dot(v, to) / Math.max(1 + dot(along, to), 1e-3)));
const mix = (a: number, b: number, t: number) => a + (b - a) * t;

/**
 * Vertex `around` (of `TubeRadial`, or a corner after them: `TubeCorners`) of a profile (`TubeProfile`) of half the
 * width `w` and half the height `h`
 */
function tubeSection(profile: number, around: number, sideEnd: boolean, w: number, h: number) {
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
      nx: own || sideEnd ? nx : -ny,
      ny: own || sideEnd ? ny : nx,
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
  /** the vertex id around of a level's `b`-th (`end`: as a quad's end) */
  const at = (b: number, end = false) => getTubeAround(TubeRadial, r, b, end);
  const words = new Int32Array(data.buffer, data.byteOffset, data.length);
  const vertices: number[] = [];
  const normals: number[] = [];
  const groups: number[] = [];
  const points: number[] = [];
  const indices: number[] = [];

  const position = (i: number): V3 => [data[i * TubeStride], data[i * TubeStride + 1], data[i * TubeStride + 2]];
  /** the direction across at point `i`, or the offset to its point beyond (`TubeStraightStart`) */
  const direction = (i: number): V3 => [data[i * TubeStride + 4], data[i * TubeStride + 5], data[i * TubeStride + 6]];
  const codeOf = (i: number) => data[i * TubeStride + 9];
  const beyondOf = (i: number, atEnd: boolean): V3 =>
    atEnd && (codeOf(i) & TubeStraightStart) !== 0 ? mul(direction(i), -1) : direction(i);
  const axisEnd = (i: number, atEnd: boolean): V3 => {
    const beyond = beyondOf(i, atEnd);
    return sub(add(position(i), beyond), mul(unit(beyond), TubeStraightStep));
  };
  const acrossAt = (i: number): V3 => {
    const isStart = (codeOf(i) & TubeStraightStart) !== 0;
    const isEnd = (codeOf(i) & TubeStraightEnd) !== 0;
    if (!isStart && !isEnd) return direction(i);
    const j = isStart ? i + 1 : i - 1;
    if ((isStart && isEnd) || (codeOf(j) & (TubeStraightStart | TubeStraightEnd)) !== 0) return [1, 0, 0];
    return direction(j);
  };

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
    const straightStart = (code & TubeStraightStart) !== 0;
    const straightEnd = (code & TubeStraightEnd) !== 0;
    const hasNext = after >= 1 && !straightEnd && (code & (TubeAxisAfter | TubeEndAfter)) === 0;
    const dirHere = acrossAt(item);
    const dirNext = hasNext ? direction(item + 1) : dirHere;
    // how far a chain goes past its end's point
    const overhangOf = (i: number) =>
      data[i * TubeStride + 10] < 0 ? -data[i * TubeStride + 10] : 2 * data[i * TubeStride + 8];
    const overhang = overhangOf(item);

    /**
     * What the vertices of ring `ring` (of `TubeLinear`) have in common, those around it or its corners (`isCorner`): the
     * curve and its frame there. Why apart from `vertex`: made again for each vertex it was most of a pack's load where
     * cartoons are meshes
     */
    const createFrame = (ring: number, isCorner: boolean) => {
      let spanT = ring / TubeLinear;
      // a round cap: the span closes to a pole at its end, as half an ellipsoid
      const domed = (code & TubeRoundCaps) !== 0 && !isCorner && (startCap || endCap);
      let domeAngle = 0;
      let domeSide = 0;
      if (domed) {
        const spanFrom = before === 0 ? 0.5 : 0;
        const spanTo = after === 0 ? 0.5 : 1;
        const both = startCap && endCap;
        const atStart = startCap && (!endCap || spanT < 0.5);
        const domeFrom = both ? 0.5 * (spanFrom + spanTo) : startCap ? spanTo : spanFrom;
        const domeTo = atStart ? spanFrom : spanTo;
        const u = both ? Math.abs(2 * spanT - 1) : startCap ? 1 - spanT : spanT;
        domeAngle = (u * Math.PI) / 2;
        domeSide = atStart ? -1 : 1;
        spanT = domeFrom + (domeTo - domeFrom) * Math.sin(domeAngle);
      }
      let t = spanT;
      if (before === 0) t = Math.max(t, 0.5);
      if (after === 0) t = Math.min(t, 0.5);
      const firstHalf = t < 0.5;
      // the half beyond the point where the trace is continued straight: not the chain's next points'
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
      if (beyondStart) {
        const beyond = beyondOf(item, false);
        p3 = straightEnd ? sub(p1, beyond) : position(item + 1);
        p2 = p1;
        p1 = add(p2, beyond);
        p0 = add(p1, mul(unit(beyond), TubeStraightStep));
      } else if (beyondEnd) {
        const beyond = beyondOf(item, true);
        p0 = straightStart ? sub(p1, beyond) : position(item - 1);
        p2 = add(p1, beyond);
        p3 = add(p2, mul(unit(beyond), TubeStraightStep));
      } else {
        const codeA = codeOf(ia);
        const codeB = codeOf(ib);
        if ((codeA & TubeStraightStart) !== 0) p0 = add(p1, beyondOf(ia, false));
        if ((codeB & TubeStraightEnd) !== 0) p3 = add(p2, beyondOf(ib, true));
        // next to a helix along its axis: as far beyond the axis' end as from here to it
        if ((codeA & TubeAxisAfter) !== 0) {
          p2 = sub(mul(axisEnd(ib, false), 2), p1);
          p3 = sub(mul(p2, 2), p1);
        }
        // (a chain's last point: no segment, both its points the same)
        if (hasB && (codeB & TubeAxisBefore) !== 0) {
          p1 = sub(mul(axisEnd(ia, true), 2), p2);
          p0 = sub(mul(p1, 2), p2);
        }
        if ((codeA & TubeAxisBefore) !== 0) p0 = sub(mul(axisEnd(ia - 1, true), 2), p1);
        if ((codeB & TubeAxisAfter) !== 0) p3 = sub(mul(axisEnd(ib + 1, false), 2), p2);
      }
      const capTension = (firstHalf ? startCap : endCap) ? 0.5 : pointTension;
      const tension = mix(capTension, pointTension, firstHalf ? spanT : 1 - spanT);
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
      const chordIn = firstHalf ? sub(p2, p1) : sub(p1, p0);
      const chordOut = firstHalf ? sub(p3, p2) : sub(p2, p1);
      const midAlong = dot(unit(add(dirHere, dirNext)), unit(add(unit(chordIn), unit(chordOut))));
      if (hasNext && dot(chordIn, chordIn) > 1e-12 && midAlong * midAlong > TubeTightTurn) {
        const alongHere = tubeAlong(chordIn, dirHere);
        const alongNext = tubeAlong(chordOut, dirNext);
        const side = dot(tubeTransport(dirHere, alongHere, alongNext), dirNext) < 0 ? -1 : 1;
        const acrossHere = tubeTransport(dirHere, alongHere, tangent);
        const acrossNext = mul(tubeTransport(dirNext, alongNext, tangent), side);
        const acrossSide = cross(tangent, acrossHere);
        const angle = t * Math.atan2(dot(acrossSide, acrossNext), dot(acrossHere, acrossNext));
        across = add(mul(acrossHere, Math.cos(angle)), mul(acrossSide, Math.sin(angle)));
      } else {
        const dirOff = sub(dirNext, mul(dirHere, dirDot));
        if (dirDot < 0.9995 && dot(dirOff, dirOff) > 1e-12) {
          const angle = Math.acos(dirDot) * t;
          across = add(mul(dirHere, Math.cos(angle)), mul(normalize(dirOff), Math.sin(angle)));
        }
      }
      across = sub(across, mul(tangent, dot(across, tangent)));
      if (dot(across, across) < 1e-12) across = cross(tangent, Math.abs(tangent[0]) > 0.9 ? [0, 1, 0] : [1, 0, 0]);
      across = normalize(across);
      if (domed) {
        if (domeSide < 0 ? before === 0 : after === 0)
          curve = add(curve, mul(tangent, domeSide * overhang * Math.sin(domeAngle)));
      } else if (before === 0 && spanT <= 0.5) curve = sub(curve, mul(tangent, overhang));
      else if (after === 0 && spanT >= 0.5) curve = add(curve, mul(tangent, overhang));
      const binormal = cross(tangent, across);
      const dome = domed ? { share: Math.cos(domeAngle), side: domeSide } : undefined;
      return { spanT, dome, firstHalf, ia, ib, s, p1, spanLength, curve, tangent, across, binormal };
    };
    const frames: ReturnType<typeof createFrame>[] = [];
    const getFrame = (ring: number, isCorner: boolean) =>
      (frames[ring * 2 + (isCorner ? 1 : 0)] ??= createFrame(ring, isCorner));

    /** the profiles at both ends of a half span at vertex `id` around: one for all its rings */
    const createSections = (firstHalf: boolean, ia: number, ib: number, id: number) => {
      const sideEnd = id >= TubeSideEnds;
      const around = sideEnd ? (id - TubeSideEnds) * (TubeRadial / 4) + TubeRadial / 8 : id;
      const own = firstHalf ? startCap : endCap;
      const section = (c: number, w: number, h: number) => {
        const profile = (c >> 6) & 7;
        const q = tubeSection(profile % TubeProfileTurned, around, sideEnd, w, h);
        const flat = around >= TubeRadial ? 2 : profile % TubeProfileTurned === 2 ? 1 : 0;
        return profile >= TubeProfileTurned ? { x: -q.y, y: q.x, nx: -q.ny, ny: q.nx, flat } : { ...q, flat };
      };
      // up to a cap its own profile, the size on to the neighbor's, an arrow's width its own
      const beside = firstHalf ? item - (before >= 1 ? 1 : 0) : item + (after >= 1 ? 1 : 0);
      const sizeTo = own ? overhangOf(beside) / Math.max(overhang, 1e-6) : 1;
      const of = (i: number, isBeside: boolean) => {
        const k = i * TubeStride;
        if (!own) return section(data[k + 9], data[k + 7], data[k + 8]);
        return isBeside
          ? section(code, width * (arrow > 0 ? 1 : sizeTo), height * sizeTo)
          : section(code, width, height);
      };
      return { around, a: of(ia, firstHalf), b: of(ib, !firstHalf) };
    };
    const sections: [ReturnType<typeof createSections>[], ReturnType<typeof createSections>[]] = [[], []];

    /** the vertex of ring `ring` (of `TubeLinear`) and `id` around (of `TubeRadial`): its position, normal, tangent */
    const vertex = (ring: number, id: number) => {
      const isCorner = id < TubeSideEnds && id >= TubeRadial;
      const f = getFrame(ring, isCorner);
      const { spanT, dome, s, curve, tangent, across, binormal } = f;
      const { around, a, b } = (sections[f.firstHalf ? 0 : 1][id] ??= createSections(f.firstHalf, f.ia, f.ib, id));
      let x = mix(a.x, b.x, s);
      let y = mix(a.y, b.y, s);
      const nl = Math.max(Math.hypot(mix(a.nx, b.nx, s), mix(a.ny, b.ny, s)), 1e-20);
      const nx = mix(a.nx, b.nx, s) / nl;
      const ny = mix(a.ny, b.ny, s) / nl;
      let normal = add(mul(across, nx), mul(binormal, ny));
      if (arrow > 0) {
        // to nothing at its span's end (of a chain's first or last point half a span)
        const rate = before === 0 || after === 0 ? 2 : 1;
        x *= arrow * Math.max(0, Math.min(1, ((after === 0 ? 0.5 : 1) - spanT) * rate));
        const taper = (rate * arrow * width) / Math.max(f.spanLength, 1e-6);
        normal = normalize(add(normal, mul(tangent, Math.abs(nx) * taper)));
      }
      if (dome) {
        x *= dome.share;
        y *= dome.share;
        const lean = (dome.share * Math.PI) / 2;
        normal = normalize(add(mul(normal, Math.sin(lean)), mul(tangent, dome.side * Math.cos(lean))));
      }
      let at = add(add(curve, mul(across, x)), mul(binormal, y));
      if (before === 0 && after === 0) {
        // a chain of one point: a sphere, as far around it as a chain goes past its end
        const polar = (Math.PI * ring) / TubeLinear;
        const azimuth =
          around >= TubeRadial
            ? Math.PI / 4 + (Math.PI / 2) * (around - TubeRadial)
            : ((2 * Math.PI) / TubeRadial) * around;
        normal = add(
          mul(tangent, -Math.cos(polar)),
          mul(add(mul(across, Math.cos(azimuth)), mul(binormal, Math.sin(azimuth))), Math.sin(polar)),
        );
        at = add(f.p1, mul(normal, overhang));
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
     * A side's triangle: by its vertices' normals, or flat, of a flat strip or a plank, as the fragment stage shades
     * it: `flat` by its first vertex
     */
    const triangle = (i: number, j: number, k: number, flat: number) => {
      const [a, b, c] = [i, j, k].map((v): V3 => [vertices[v * 3], vertices[v * 3 + 1], vertices[v * 3 + 2]]);
      const face = cross(sub(b, a), sub(c, a));
      if (dot(face, face) < 1e-20) return;
      const n = normalize(face);
      if (r !== 2 && flat <= 1.5) indices.push(i, j, k);
      else indices.push(push(a, n), push(b, n), push(c, n));
    };

    // the span's rings
    const base = vertices.length / 3;
    const flats: number[] = [];
    // by ring and vertex around, of the quad it starts and of the one it ends (the same but at a rectangle's corners)
    const starts: number[] = [];
    const ends: number[] = [];
    const ringVertex = (ring: number, id: number) => {
      const v = vertex(ring, id);
      flats.push(v.flat);
      return push(v.at, v.normal);
    };
    for (let a = 0; a <= l; ++a) {
      for (let b = 0; b < r; ++b) {
        const start = ringVertex(a * ls, at(b));
        starts.push(start);
        ends.push(at(b, true) === at(b) ? start : ringVertex(a * ls, at(b, true)));
      }
    }
    for (let a = 0; a < l; ++a) {
      for (let b = 0; b < r; ++b) {
        const v00 = starts[a * r + b];
        const v01 = ends[a * r + ((b + 1) % r)];
        const v10 = starts[(a + 1) * r + b];
        const v11 = ends[(a + 1) * r + ((b + 1) % r)];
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
