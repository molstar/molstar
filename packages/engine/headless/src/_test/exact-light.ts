/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { Camera } from '@molstar/graphics/canvas3d/camera';
import type { getDisplayLight } from '@molstar/graphics/gl/renderer';
import type { Atom } from './traced-light.js';

// The light on atoms, cast at their spheres themselves and not marched through a depth: what the trace is held to
// (`traced-light`). All in view space.

/** A point of an atom's surface */
export interface SurfacePoint {
  readonly atom: number;
  readonly position: Vec3;
  readonly normal: Vec3;
}

export interface AtomRays {
  /** the point that a pixel's center shows, from the view's top left; undefined where it shows no atom */
  getPoint(x: number, y: number): SurfacePoint | undefined;
  /** whether a ray from `point` in `direction` meets another atom */
  isBlocked(point: SurfacePoint, direction: Vec3): boolean;
  /** where it first does */
  getNext(point: SurfacePoint, direction: Vec3): SurfacePoint | undefined;
}

/** The radius of `addAtoms`' atoms: a spacefill of CA atoms alone draws them twice as large as they are */
const Radius = 2 * 1.7;

/** Rays cast at `atoms` as `camera`'s view shows them, in perspective */
export function createAtomRays(camera: Camera, atoms: readonly Atom[]): AtomRays {
  const centers = atoms.map((a) => Vec3.transformMat4(Vec3(), Vec3.create(...a.position), camera.view));
  const { viewport, projection } = camera;

  /** how far along the unit vector `direction` the ray from `origin` enters `atom`; undefined where it does not */
  const enter = (origin: Vec3, direction: Vec3, atom: number) => {
    const to = Vec3.sub(Vec3(), centers[atom], origin);
    const along = Vec3.dot(to, direction);
    const inside = along * along - Vec3.squaredMagnitude(to) + Radius * Radius;
    if (along <= 0 || inside < 0) return;
    return along - Math.sqrt(inside);
  };

  /** where the ray from `origin` along the unit vector `direction` first enters an atom but `from`, its own */
  const cast = (origin: Vec3, direction: Vec3, from = -1): SurfacePoint | undefined => {
    let atom = -1;
    let distance = Infinity;
    centers.forEach((_, i) => {
      const d = i === from ? undefined : enter(origin, direction, i);
      if (d === undefined || d >= distance) return;
      atom = i;
      distance = d;
    });
    if (atom < 0) return;
    const position = Vec3.scaleAndAdd(Vec3(), origin, direction, distance);
    const normal = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), position, centers[atom]));
    return { atom, position, normal };
  };

  const eye = Vec3();
  return {
    getPoint(x, y) {
      const direction = Vec3.create(
        (((x + 0.5) / viewport.width) * 2 - 1 + projection[8]) / projection[0],
        (1 - ((y + 0.5) / viewport.height) * 2 + projection[9]) / projection[5],
        -1,
      );
      return cast(eye, Vec3.normalize(direction, direction));
    },
    isBlocked({ atom, position }, direction) {
      const unit = Vec3.normalize(Vec3(), direction);
      return centers.some((_, i) => i !== atom && enter(position, unit, i) !== undefined);
    },
    getNext({ atom, position }, direction) {
      return cast(position, Vec3.normalize(Vec3(), direction), atom);
    },
  };
}

/** The `i`th of `count` evenly spread points of the unit sphere (a Fibonacci lattice) */
export function spherePoint(out: Vec3, i: number, count: number) {
  const z = 1 - (2 * i + 1) / count;
  const r = Math.sqrt(1 - z * z);
  const a = i * Math.PI * (3 - Math.sqrt(5));
  return Vec3.set(out, r * Math.cos(a), r * Math.sin(a), z);
}

/** The share of an even light from all around that reaches `point`, as much from a direction as it faces it */
export function castSkyShare(rays: AtomRays, point: SurfacePoint, count = 1024) {
  const direction = Vec3();
  let free = 0;
  for (let i = 0; i < count; ++i) {
    Vec3.add(direction, point.normal, spherePoint(direction, i, count));
    if (!rays.isBlocked(point, direction)) free += 1;
  }
  return free / count;
}

/** The share of what is around `point` that is `atom`, as much in a direction as it faces it */
export function castShareOf(rays: AtomRays, point: SurfacePoint, atom: number, count = 256) {
  const direction = Vec3();
  let met = 0;
  for (let i = 0; i < count; ++i) {
    Vec3.add(direction, point.normal, spherePoint(direction, i, count));
    if (rays.getNext(point, direction)?.atom === atom) met += 1;
  }
  return met / count;
}

/** The share of a light that reaches `point`, `toLight` the unit vector to it, as `softness` spreads its rays */
export function castLightShare(rays: AtomRays, point: SurfacePoint, toLight: Vec3, softness: number, count = 256) {
  const direction = Vec3();
  let free = 0;
  for (let i = 0; i < count; ++i) {
    Vec3.scaleAndAdd(direction, toLight, spherePoint(direction, i, count), softness);
    // none from below the surface's horizon
    const up = Vec3.dot(direction, point.normal);
    if (up < 0) Vec3.scaleAndAdd(direction, direction, point.normal, -2 * up);
    if (!rays.isBlocked(point, direction)) free += 1;
  }
  return free / count;
}

/** What a path's rays take of `spherePoint`'s points, each its own order of them: odd, so all of a power of two */
const Strides = [1, 577, 181, 389];

/**
 * The light that atoms of `colors` reflect onto `point`, before its own color, by `count` paths of `bounces` rays: each
 * atom that one meets is lit by the lights in sight of it, by the ambient light if the path leaves from there, and
 * colors what it reflects. `ambient`: what the ambient light brings from a direction (a unit vector), not the same from
 * everywhere
 */
export function castReflected(
  rays: AtomRays,
  point: SurfacePoint,
  colors: readonly Vec3[],
  light: ReturnType<typeof getDisplayLight>,
  bounces: number,
  count = 256,
  ambient?: (out: Vec3, direction: Vec3) => Vec3,
) {
  const out = Vec3();
  const through = Vec3();
  const direction = Vec3();
  const lit = Vec3();
  const add = (irradiance: Vec3) => Vec3.add(out, out, Vec3.mul(irradiance, irradiance, through));
  for (let i = 0; i < count; ++i) {
    Vec3.set(through, 1, 1, 1);
    let at = point;
    for (let bounce = 0; bounce < bounces; ++bounce) {
      Vec3.add(direction, at.normal, spherePoint(direction, (i * Strides[bounce]) % count, count));
      const next = rays.getNext(at, direction);
      if (!next) {
        if (bounce > 0) {
          add(ambient ? ambient(lit, Vec3.normalize(direction, direction)) : Vec3.copy(lit, light.ambient));
        }
        break;
      }
      at = next;
      Vec3.mul(through, through, colors[at.atom]);
      for (let j = 0; j < light.count; ++j) {
        Vec3.negate(direction, Vec3.fromArray(direction, light.direction, j * 3));
        const facing = Vec3.dot(at.normal, direction);
        if (facing <= 0 || rays.isBlocked(at, direction)) continue;
        add(Vec3.scale(lit, Vec3.fromArray(lit, light.color, j * 3), facing));
      }
    }
  }
  return Vec3.scale(out, out, 1 / count);
}
