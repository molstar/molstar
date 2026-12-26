/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The camera that shows a place as large as the picture has room for (`_spec` §7).

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { type Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { StructureElement as SE } from '@molstar/model/model/structure/structure/element';
import type { StructPlugin } from '@molstar/struct-plugin';

type CameraState = StructPlugin['models']['camera'] extends { view(id?: string): { readonly value: infer S } }
  ? S
  : never;
type Triple = readonly [number, number, number];

/** Around the atoms, Å: their own size, and what is written beside them. */
const Margin = 2;
/** A place smaller than this, Å from its middle, is framed as one this large. */
const Smallest = 4;

/** `now` moved to all of `loci`, seen `from` a side (none: its own); none where there is no atom. */
export function fitted(
  loci: SE.Loci,
  now: CameraState,
  aspect: number,
  from?: readonly number[],
  /** Where the structure lies: `loci` is of it as it was loaded. */
  place?: Mat4,
): Pick<CameraState, 'position' | 'target' | 'up' | 'radius'> | undefined {
  // the picture's axes: `z` toward the viewer
  const z = from ? Vec3.create(from[0], from[1], from[2]) : Vec3.sub(Vec3(), vec(now.position), vec(now.target));
  if (!(Vec3.magnitude(z) > 0)) Vec3.set(z, 0, 0, 1);
  Vec3.normalize(z, z);
  // (a side said is the same picture whatever was looked at before: the file's `y` up, or its `z` where that is the side)
  const up = !from ? vec(now.up) : Math.abs(z[1]) < 0.99 ? Vec3.create(0, 1, 0) : Vec3.create(0, 0, 1);
  const x = Vec3.cross(Vec3(), up, z);
  if (Vec3.magnitude(x) < 1e-3) Vec3.cross(x, Math.abs(z[1]) < 0.9 ? Vec3.unitY : Vec3.unitX, z);
  Vec3.normalize(x, x);
  const y = Vec3.cross(Vec3(), z, x);

  const p = Vec3();
  /** Every atom, along the picture's axes. */
  const eachAtom = (f: (px: number, py: number, pz: number) => void) => {
    for (const { unit, indices } of loci.elements)
      for (let i = 0, n = OrderedSet.size(indices); i < n; i++) {
        unit.conformation.position(unit.elements[OrderedSet.getAt(indices, i)], p);
        if (place) Vec3.transformMat4(p, p, place);
        f(Vec3.dot(p, x), Vec3.dot(p, y), Vec3.dot(p, z));
      }
  };
  const lo = [Infinity, Infinity, Infinity];
  const hi = [-Infinity, -Infinity, -Infinity];
  eachAtom((...at) => {
    for (let k = 0; k < 3; k++) {
      lo[k] = Math.min(lo[k], at[k]);
      hi[k] = Math.max(hi[k], at[k]);
    }
  });
  if (lo[0] > hi[0]) return undefined;
  const [cx, cy, cz] = [0, 1, 2].map((k) => (lo[k] + hi[k]) / 2);

  const tall = Math.tan((now.fov * Math.PI) / 360);
  const wide = tall * aspect;
  const isDeep = now.projection === 'perspective';
  let distance = Smallest / Math.min(tall, wide);
  let radius = 0;
  eachAtom((px, py, pz) => {
    const [dx, dy, dz] = [Math.abs(px - cx), Math.abs(py - cy), pz - cz];
    const needed = Math.max((dx + Margin) / wide, (dy + Margin) / tall) + (isDeep ? dz : 0);
    distance = Math.max(distance, needed);
    radius = Math.max(radius, dx * dx + dy * dy + dz * dz);
  });

  const target = Vec3();
  Vec3.scaleAndAdd(target, target, x, cx);
  Vec3.scaleAndAdd(target, target, y, cy);
  Vec3.scaleAndAdd(target, target, z, cz);
  const position = Vec3.scaleAndAdd(Vec3(), target, z, distance);
  // (what is around a small place is still drawn: the radius is what is not cut away)
  return {
    position: triple(position),
    target: triple(target),
    up: triple(y),
    radius: Math.max(Math.sqrt(radius) + 4, 8),
  };
}

const vec = (t: Triple) => Vec3.create(t[0], t[1], t[2]);
const triple = (v: Vec3): Triple => [v[0], v[1], v[2]];
