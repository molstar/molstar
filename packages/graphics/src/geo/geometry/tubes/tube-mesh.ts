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
  readonly points: Uint32Array;
  readonly vertexCount: number;
  readonly triangleCount: number;
}

type V3 = [number, number, number];

// vector math of its own, not `Vec3`'s: values returned (no `out` argument), so a line reads as the vertex stage's
// expression it mirrors (the tubes program's, `TubesShaderCode`). For what is made once a ring: what is made a vertex or
// a triangle is in plain numbers and typed arrays (a pack's cartoons are millions of them)
const sub = (a: V3, b: V3): V3 => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const add = (a: V3, b: V3): V3 => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
const mul = (a: V3, s: number): V3 => [a[0] * s, a[1] * s, a[2] * s];
const dot = (a: V3, b: V3) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const cross = (a: V3, b: V3): V3 => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
// (`Math.hypot` is several times slower)
const normalize = (a: V3): V3 => mul(a, 1 / Math.max(Math.sqrt(dot(a, a)), 1e-20));
const unit = (v: V3): V3 => (dot(v, v) > 1e-12 ? normalize(v) : [0, 0, 1]);
const tubeAlong = (chord: V3, across: V3) => unit(sub(chord, mul(across, dot(chord, across))));
const tubeTransport = (v: V3, along: V3, to: V3) =>
  sub(v, mul(add(along, to), dot(v, to) / Math.max(1 + dot(along, to), 1e-3)));
const mix = (a: number, b: number, t: number) => a + (b - a) * t;

/** How many points' profiles `createTubeMesh` keeps: a span's own, the one before and the one after it */
const SectionSlots = 3;

/** The numbers of a profile's vertex (`writeTubeSection`): its place and its normal */
const SectionStride = 4;

/**
 * Vertex `id` around (`getTubeAround`) of a point's profile (`code`'s: `TubeProfile`) of half the width `w` and half the
 * height `h`, into `out` from `o` (`SectionStride`)
 */
function writeTubeSection(out: Float64Array, o: number, code: number, id: number, w: number, h: number) {
  const sideEnd = id >= TubeSideEnds;
  const around = sideEnd ? (id - TubeSideEnds) * (TubeRadial / 4) + TubeRadial / 8 : id;
  const given = (code >> 6) & 7;
  const profile = given % TubeProfileTurned;
  let x: number;
  let y: number;
  let nx: number;
  let ny: number;
  if (around >= TubeRadial) {
    const angle = Math.PI / 4 + (Math.PI / 2) * (around - TubeRadial);
    const sx = Math.sign(Math.cos(angle));
    const sy = Math.sign(Math.sin(angle));
    x = sx * w;
    y = sy * h;
    nx = sx * Math.SQRT1_2;
    ny = sy * Math.SQRT1_2;
  } else if (profile === 2) {
    const quarter = Math.floor(around / (TubeRadial / 4));
    const m = around % (TubeRadial / 4);
    const angle = (Math.PI / 2) * quarter;
    const qx = Math.round(Math.cos(angle));
    const qy = Math.round(Math.sin(angle));
    const en = Math.abs(qx * w + qy * h);
    const ea = Math.abs(-qy * w + qx * h);
    const own = m < TubeRadial / 8;
    const toCorner = own ? m / (TubeRadial / 8 - 1) : 1;
    const toSide = own ? 1 : 1 - (m - TubeRadial / 8) / (TubeRadial / 8);
    x = qx * en * toSide - qy * ea * toCorner;
    y = qy * en * toSide + qx * ea * toCorner;
    nx = own || sideEnd ? qx : -qy;
    ny = own || sideEnd ? qy : qx;
  } else if (profile === 1 && w > h) {
    const angle = ((2 * Math.PI) / TubeRadial) * (around + 0.5);
    nx = Math.cos(angle);
    ny = Math.sin(angle);
    x = h * nx + Math.sign(nx) * (w - h);
    y = h * ny;
  } else {
    const angle = ((2 * Math.PI) / TubeRadial) * around;
    const c = Math.cos(angle);
    const s = Math.sin(angle);
    x = w * c;
    y = h * s;
    nx = Math.max(h, 1e-6) * c;
    ny = Math.max(w, 1e-6) * s;
    const l = Math.sqrt(nx * nx + ny * ny);
    nx /= l;
    ny /= l;
  }
  // a profile turned by a quarter
  const turned = given >= TubeProfileTurned;
  out[o] = turned ? -y : x;
  out[o + 1] = turned ? x : y;
  out[o + 2] = turned ? -ny : nx;
  out[o + 3] = turned ? nx : ny;
}

/** What a mesh is written into, grown as it needs: `room` before what is written without a look */
class TubeMeshBuilder {
  vertices: Float32Array;
  normals: Float32Array;
  groups: Uint32Array;
  points: Uint32Array;
  indices: Uint32Array;
  vertexCount = 0;
  indexCount = 0;

  constructor(vertexCapacity: number, indexCapacity: number) {
    this.vertices = new Float32Array(vertexCapacity * 3);
    this.normals = new Float32Array(vertexCapacity * 3);
    this.groups = new Uint32Array(vertexCapacity);
    this.points = new Uint32Array(vertexCapacity);
    this.indices = new Uint32Array(indexCapacity);
  }

  /** room for as many more */
  room(vertices: number, indices: number) {
    const grown = <T extends Float32Array | Uint32Array>(array: T, length: number): T => {
      const out = new (array.constructor as new (length: number) => T)(length);
      out.set(array);
      return out;
    };
    if (this.vertexCount + vertices > this.groups.length) {
      const capacity = Math.max(this.vertexCount + vertices, Math.ceil(this.groups.length * 1.5));
      this.vertices = grown(this.vertices, capacity * 3);
      this.normals = grown(this.normals, capacity * 3);
      this.groups = grown(this.groups, capacity);
      this.points = grown(this.points, capacity);
    }
    if (this.indexCount + indices > this.indices.length) {
      this.indices = grown(this.indices, Math.max(this.indexCount + indices, Math.ceil(this.indices.length * 1.5)));
    }
  }

  vertex(x: number, y: number, z: number, nx: number, ny: number, nz: number, group: number, point: number) {
    const i = this.vertexCount++;
    this.vertices[i * 3] = x;
    this.vertices[i * 3 + 1] = y;
    this.vertices[i * 3 + 2] = z;
    this.normals[i * 3] = nx;
    this.normals[i * 3 + 1] = ny;
    this.normals[i * 3 + 2] = nz;
    this.groups[i] = group;
    this.points[i] = point;
    return i;
  }

  triangle(a: number, b: number, c: number) {
    this.indices[this.indexCount++] = a;
    this.indices[this.indexCount++] = b;
    this.indices[this.indexCount++] = c;
  }

  finish(): TubeMesh {
    const { vertexCount, indexCount } = this;
    return {
      vertices: this.vertices.slice(0, vertexCount * 3),
      normals: this.normals.slice(0, vertexCount * 3),
      indices: this.indices.slice(0, indexCount),
      groups: this.groups.slice(0, vertexCount),
      points: this.points.slice(0, vertexCount),
      vertexCount,
      triangleCount: indexCount / 3,
    };
  }
}

/**
 * The surface of the tube of `pointCount` control points `data` (`Tubes.pointData`) at grid `level`
 * (`TubeLevelSegments`), as the vertex stage makes it (the same curve, frames, profiles, arrows, chain ends and
 * caps), for what needs triangles (an export). A span's side by smooth normals or flat as the fragment stage shades
 * it, a cap a fan of its own vertices (flat); points held for their neighbors alone are not in it, a triangle of no
 * area neither (a chain end's fold, an arrow's tip), a vertex of no triangle neither. Its vertices a span's by ring and
 * then around (of a flat side: by triangle), its caps' after them
 */
export function createTubeMesh(data: Float32Array, pointCount: number, level: number): TubeMesh {
  const [l, r] = TubeLevelSegments[Math.max(0, Math.min(TubeLevelSegments.length - 1, level))];
  const ls = TubeLinear / l;
  // the vertex ids around: a level's, then the ends of the sides that have one of their own (a rectangle's corners)
  const ids: number[] = [];
  for (let b = 0; b < r; ++b) ids.push(getTubeAround(TubeRadial, r, b));
  /** by `b` its quad's end's place in `ids` */
  const endOf: number[] = [];
  for (let b = 0; b < r; ++b) {
    const id = getTubeAround(TubeRadial, r, b, true);
    endOf.push(id === ids[b] ? b : ids.push(id) - 1);
  }
  const rn = ids.length;
  /** whether the ids are a profile's corners: at the coarse grid of four around, all of them */
  const isCorner = r === 4;
  const words = new Int32Array(data.buffer, data.byteOffset, data.length);

  // the profiles of the last points read (`getSection`), a point's of the spans before, of and after it, then the two
  // beside a point's caps (`getCapSection`)
  const sections = new Float64Array((SectionSlots + 2) * rn * SectionStride);
  const sectionOf = new Int32Array(SectionSlots).fill(-1);
  /** where the profile of point `i` is in `sections`, by `ids` */
  const getSection = (i: number) => {
    const slot = i % SectionSlots;
    const o = slot * rn * SectionStride;
    if (sectionOf[slot] !== i) {
      sectionOf[slot] = i;
      const k = i * TubeStride;
      for (let j = 0; j < rn; ++j) {
        writeTubeSection(sections, o + j * SectionStride, data[k + 9], ids[j], data[k + 7], data[k + 8]);
      }
    }
    return o;
  };

  // a span's vertices, by ring and `ids`
  const spanVertices = (l + 1) * rn;
  const at = new Float64Array(spanVertices * 3);
  const normal = new Float64Array(spanVertices * 3);
  /** a vertex's in the mesh: -1 of no triangle, else set once written */
  const written = new Int32Array(spanVertices);
  // its triangles, three vertices each: those of an area
  const triangles = new Int32Array(l * r * 6);

  let visible = 0;
  for (let i = 0; i < pointCount; ++i) if ((data[i * TubeStride + 9] & TubeHidden) === 0) visible += 1;
  // room for the sides, their triangles smooth or (a strip's, a plank's) all flat, and a chain's caps; more as it is needed
  const builder = new TubeMeshBuilder(
    visible * (r <= 4 ? l * r * 6 : spanVertices) + 2 * (r + 1),
    (visible * l + 1) * r * 6,
  );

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
  /** how far a chain goes past its end's point */
  const overhangOf = (i: number) =>
    data[i * TubeStride + 10] < 0 ? -data[i * TubeStride + 10] : 2 * data[i * TubeStride + 8];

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
    const overhang = overhangOf(item);

    /**
     * Where the profile beside a cap is in `sections`: the item's own, the size on to the neighbor's, an arrow's width
     * its own
     */
    const getCapSection = (atEnd: boolean) => {
      const beside = atEnd ? item + (after >= 1 ? 1 : 0) : item - (before >= 1 ? 1 : 0);
      const sizeTo = overhangOf(beside) / Math.max(overhang, 1e-6);
      if (sizeTo === 1) return getSection(item);
      const o = (SectionSlots + (atEnd ? 1 : 0)) * rn * SectionStride;
      const w = width * (arrow > 0 ? 1 : sizeTo);
      for (let j = 0; j < rn; ++j) {
        writeTubeSection(sections, o + j * SectionStride, code, ids[j], w, height * sizeTo);
      }
      return o;
    };
    const capSections = [startCap ? getCapSection(false) : 0, endCap ? getCapSection(true) : 0];

    /** what the vertices of ring `ring` (of `TubeLinear`) have in common: the curve and its frame there */
    const createFrame = (ring: number) => {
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
      const spanLength = Math.sqrt(dot(tangent, tangent));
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

    // a chain of one point: a sphere, as far around it as a chain goes past its end
    const isSphere = before === 0 && after === 0;
    // its sides flat, a strip's or a plank's, as the fragment stage shades them
    const isFlat = r === 2 || (isCorner && !isSphere);
    // an arrow's width: to nothing at its span's end (of a chain's first or last point half a span)
    const arrowRate = before === 0 || after === 0 ? 2 : 1;
    const arrowEnd = after === 0 ? 0.5 : 1;
    let first: ReturnType<typeof createFrame> | undefined;
    let last: ReturnType<typeof createFrame> | undefined;
    // the span's rings
    for (let a = 0; a <= l; ++a) {
      const ring = a * ls;
      const f = createFrame(ring);
      if (a === 0) first = f;
      last = f;
      const { s, curve, tangent, across, binormal, dome } = f;
      // the profiles at both ends of the half span: up to a cap its own at both
      const own = f.firstHalf ? startCap : endCap;
      const sa = own ? (f.firstHalf ? capSections[0] : getSection(item)) : getSection(f.ia);
      const sb = own ? (f.firstHalf ? getSection(item) : capSections[1]) : getSection(f.ib);
      const narrow = arrow > 0 ? arrow * Math.max(0, Math.min(1, (arrowEnd - f.spanT) * arrowRate)) : 1;
      const taper = arrow > 0 ? (arrowRate * arrow * width) / Math.max(f.spanLength, 1e-6) : 0;
      const lean = dome ? (dome.share * Math.PI) / 2 : 0;
      const leanOut = Math.sin(lean);
      const leanAlong = dome ? dome.side * Math.cos(lean) : 0;
      const polar = (Math.PI * ring) / TubeLinear;
      for (let j = 0; j < rn; ++j) {
        const ja = sa + j * SectionStride;
        const jb = sb + j * SectionStride;
        let x = mix(sections[ja], sections[jb], s);
        let y = mix(sections[ja + 1], sections[jb + 1], s);
        let nx = mix(sections[ja + 2], sections[jb + 2], s);
        let ny = mix(sections[ja + 3], sections[jb + 3], s);
        const nl = Math.max(Math.sqrt(nx * nx + ny * ny), 1e-20);
        nx /= nl;
        ny /= nl;
        let n0 = across[0] * nx + binormal[0] * ny;
        let n1 = across[1] * nx + binormal[1] * ny;
        let n2 = across[2] * nx + binormal[2] * ny;
        if (arrow > 0) {
          x *= narrow;
          const t = Math.abs(nx) * taper;
          n0 += tangent[0] * t;
          n1 += tangent[1] * t;
          n2 += tangent[2] * t;
          const d = 1 / Math.max(Math.sqrt(n0 * n0 + n1 * n1 + n2 * n2), 1e-20);
          n0 *= d;
          n1 *= d;
          n2 *= d;
        }
        if (dome) {
          x *= dome.share;
          y *= dome.share;
          n0 = n0 * leanOut + tangent[0] * leanAlong;
          n1 = n1 * leanOut + tangent[1] * leanAlong;
          n2 = n2 * leanOut + tangent[2] * leanAlong;
          const d = 1 / Math.max(Math.sqrt(n0 * n0 + n1 * n1 + n2 * n2), 1e-20);
          n0 *= d;
          n1 *= d;
          n2 *= d;
        }
        const v = a * rn + j;
        const o = v * 3;
        if (isSphere) {
          const id = ids[j];
          const around = id >= TubeSideEnds ? (id - TubeSideEnds) * (TubeRadial / 4) + TubeRadial / 8 : id;
          const azimuth =
            around >= TubeRadial
              ? Math.PI / 4 + (Math.PI / 2) * (around - TubeRadial)
              : ((2 * Math.PI) / TubeRadial) * around;
          const u = Math.cos(azimuth) * Math.sin(polar);
          const w = Math.sin(azimuth) * Math.sin(polar);
          for (let k = 0; k < 3; ++k) {
            normal[o + k] = tangent[k] * -Math.cos(polar) + across[k] * u + binormal[k] * w;
            at[o + k] = f.p1[k] + normal[o + k] * overhang;
          }
        } else {
          at[o] = curve[0] + across[0] * x + binormal[0] * y;
          at[o + 1] = curve[1] + across[1] * x + binormal[1] * y;
          at[o + 2] = curve[2] + across[2] * x + binormal[2] * y;
          normal[o] = n0;
          normal[o + 1] = n1;
          normal[o + 2] = n2;
        }
      }
    }

    builder.room(spanVertices + l * r * 6 + 2 * (r + 1), l * r * 6 + 2 * r * 3);
    let triangleEnd = 0;
    /** a triangle of a side, if of an area: its own vertices with its normal if flat, else kept till all are known */
    const side = (i: number, j: number, k: number) => {
      const [a, b, c] = [i * 3, j * 3, k * 3];
      const ux = at[b] - at[a];
      const uy = at[b + 1] - at[a + 1];
      const uz = at[b + 2] - at[a + 2];
      const wx = at[c] - at[a];
      const wy = at[c + 1] - at[a + 1];
      const wz = at[c + 2] - at[a + 2];
      const fx = uy * wz - uz * wy;
      const fy = uz * wx - ux * wz;
      const fz = ux * wy - uy * wx;
      const area = fx * fx + fy * fy + fz * fz;
      if (area < 1e-20) return;
      if (!isFlat) {
        triangles[triangleEnd++] = i;
        triangles[triangleEnd++] = j;
        triangles[triangleEnd++] = k;
        written[i] = written[j] = written[k] = 0;
        return;
      }
      const d = 1 / Math.sqrt(area);
      const v = builder.vertexCount;
      for (const o of [a, b, c]) builder.vertex(at[o], at[o + 1], at[o + 2], fx * d, fy * d, fz * d, group, item);
      builder.triangle(v, v + 1, v + 2);
    };
    written.fill(-1);
    for (let a = 0; a < l; ++a) {
      for (let b = 0; b < r; ++b) {
        const b1 = endOf[(b + 1) % r];
        const v00 = a * rn + b;
        const v01 = a * rn + b1;
        side(v00, v01, v00 + rn);
        side(v01, v01 + rn, v00 + rn);
      }
    }
    if (triangleEnd > 0) {
      for (let v = 0; v < spanVertices; ++v) {
        if (written[v] < 0) continue;
        const o = v * 3;
        written[v] = builder.vertex(at[o], at[o + 1], at[o + 2], normal[o], normal[o + 1], normal[o + 2], group, item);
      }
      for (let i = 0; i < triangleEnd; i += 3) {
        builder.triangle(written[triangles[i]], written[triangles[i + 1]], written[triangles[i + 2]]);
      }
    }
    // its caps: a ring again and its middle, flat (not a chain of one point's, a sphere)
    if (isSphere) continue;
    for (const end of [false, true]) {
      // a round cap closes at its pole
      if ((end ? !endCap : !startCap) || ((code & TubeRoundCaps) !== 0 && r !== 4)) continue;
      const { curve, tangent } = end ? last! : first!;
      const [n0, n1, n2] = end ? tangent : mul(tangent, -1);
      const center = builder.vertex(curve[0], curve[1], curve[2], n0, n1, n2, group, item);
      const rim = center + 1;
      for (let b = 0; b < r; ++b) {
        const o = ((end ? l * rn : 0) + b) * 3;
        builder.vertex(at[o], at[o + 1], at[o + 2], n0, n1, n2, group, item);
      }
      for (let b = 0; b < r; ++b) {
        const b1 = (b + 1) % r;
        if (end) builder.triangle(center, rim + b, rim + b1);
        else builder.triangle(center, rim + b1, rim + b);
      }
    }
  }
  return builder.finish();
}
