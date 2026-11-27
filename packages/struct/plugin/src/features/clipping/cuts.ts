/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Cuts (plugin › Tools › Clipping): the clip objects of the representations, read from the engine's tree (its record
// of what is clipped, so a clip set by code or a file shows too) and grouped: the same object on several
// representations is one cut. A cut's ref is its object's `tag` (a clip manager's `clip-<id>`); an untagged one is
// `cut-<n>` by its place. The placement and reshaping are plain math over the engine's `Clip` objects.

import { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import type { State, StateObjectCell } from '@molstar/core/state';
import type { Clip } from '@molstar/core/util/clip';
import { RepresentationClip } from '@molstar/plugin/state/helpers/representation-clip';
import { ClipVolumesShape3D, ClipVolumesTag, clipVolumeTag } from '@molstar/plugin/state/transforms/shape/clip-volumes';
import type { ClippingConfig } from './config.js';

export type CutObject = RepresentationClip.Object;
export const CutShapes = ['plane', 'sphere', 'cube', 'cylinder', 'infiniteCone'] as const;
export type CutShape = (typeof CutShapes)[number];
type Placement = ClippingConfig['clipping']['placement'];

export interface Cut {
  /** The cut's ref: its tag. */
  readonly ref: string;
  readonly object: CutObject;
  /** The representation cells it is on. */
  readonly targets: readonly string[];
  /** Its drawing (a clip volumes shape), if shown. */
  readonly drawing?: string;
}

/** The representations whose geometry can be clipped, in tree order (a cut's drawing is not cut). */
export function clippableCells(state: State): StateObjectCell[] {
  const out: StateObjectCell[] = [];
  const walk = (ref: string) => {
    const cell = state.cells.get(ref);
    if (cell?.transform.tags?.includes(ClipVolumesTag)) return;
    if (cell && RepresentationClip.isClippable(cell)) out.push(cell);
    for (const child of state.tree.children.get(ref).values()) walk(child);
  };
  walk(state.tree.root.ref);
  return out;
}

/** The cuts in the scene; `global` are the engine's own "clip everything" objects, which are no cuts of ours. */
export function findCuts(state: State, global: readonly CutObject[] = []): Cut[] {
  const cuts: { object: CutObject; targets: string[] }[] = [];
  for (const cell of clippableCells(state)) {
    const clip = RepresentationClip.get(cell.transform.params)!;
    for (const object of clip.objects) {
      if (object.type === 'none' || global.some((g) => RepresentationClip.objectsEqual(object, g))) continue;
      let cut = cuts.find((c) => RepresentationClip.sameCut(c.object, object));
      if (!cut) cuts.push((cut = { object, targets: [] }));
      if (!cut.targets.includes(cell.transform.ref)) cut.targets.push(cell.transform.ref);
    }
  }
  const drawings = new Map<string, string>();
  for (const cell of state.cells.values()) {
    if (cell.transform.transformer !== ClipVolumesShape3D) continue;
    for (const t of cell.transform.tags ?? []) if (t !== ClipVolumesTag) drawings.set(t, cell.transform.ref);
  }
  return cuts.map((c, i) => {
    const drawing = c.object.tag ? drawings.get(clipVolumeTag(c.object.tag)) : undefined;
    return { ref: c.object.tag || `cut-${i + 1}`, ...c, ...(drawing ? { drawing } : {}) };
  });
}

// --- the math ---------------------------------------------------------------------------------------------------

/** A cut's local up (+Y): a plane's normal, a box's and a cylinder's axis. */
export const LocalUp = Vec3.create(0, 1, 0);
/** An infinite cone opens along its local -Z. */
const ConeOpening = Vec3.create(0, 0, -1);
const Across = Vec3.create(1, 0, 0);
const NoTurn = (): Clip.Rotation => ({ axis: Vec3.create(1, 0, 0), angle: 0 });

/** The local axis a shape's direction is: a plane's normal, a box's or a cylinder's up (+Y), a cone's opening (-Z). */
export const shapeAxis = (shape: string) => (shape === 'infiniteCone' ? ConeOpening : LocalUp);

/** The rotation (axis, degrees) that turns `from` onto `to`; half a turn about a perpendicular when opposite. */
export function rotationTo(from: Vec3, to: Vec3): Clip.Rotation {
  const a = Vec3.normalize(Vec3(), from);
  const b = Vec3.normalize(Vec3(), to);
  const axis = Vec3.cross(Vec3(), a, b);
  const dot = Vec3.dot(a, b);
  if (Vec3.magnitude(axis) < 1e-6) {
    const perpendicular = Math.abs(a[0]) < 0.9 ? Vec3.create(1, 0, 0) : Vec3.create(0, 0, 1);
    const p = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), a, perpendicular));
    return dot > 0 ? NoTurn() : { axis: p, angle: 180 };
  }
  return { axis: Vec3.normalize(axis, axis), angle: (Math.acos(Math.max(-1, Math.min(1, dot))) * 180) / Math.PI };
}

export const quatOf = (r: Clip.Rotation) =>
  Quat.setAxisAngle(Quat(), Vec3.normalize(Vec3(), r.axis), (r.angle * Math.PI) / 180);

export function rotationOf(q: Quat): Clip.Rotation {
  const axis = Vec3();
  const rad = Quat.getAxisAngle(axis, q);
  if (!Number.isFinite(rad) || Vec3.magnitude(axis) < 1e-9) return NoTurn();
  return { axis: Vec3.normalize(axis, axis), angle: (rad * 180) / Math.PI };
}

/** A direction turned by a clip object's rotation (its local axis in the world). */
export function rotated(rotation: Clip.Rotation, local: Vec3): Vec3 {
  const m = Mat4.fromRotation(Mat4(), (rotation.angle * Math.PI) / 180, rotation.axis);
  return Vec3.transformDirection(Vec3(), local, m);
}

/**
 * The rotation turning a cut's axis from where it points onto `to` by the shortest turn, its other axes along
 * (plugin › Tools › Clipping: a new direction). Continuous as `to` moves; keeping the twist instead would spin a box
 * about its axis where the axis passes the local one.
 */
export function turnedTo(object: Pick<CutObject, 'type' | 'rotation'>, to: Vec3): Clip.Rotation {
  const turn = quatOf(rotationTo(rotated(object.rotation, shapeAxis(object.type)), to));
  const q = Quat.multiply(Quat(), turn, quatOf(object.rotation));
  return rotationOf(Quat.normalize(q, q));
}

/** A cut's twist (degrees) about its axis, measured on its local +X. */
export function twistOf(object: Pick<CutObject, 'type' | 'rotation'>): number {
  const local = shapeAxis(object.type);
  const axis = rotated(object.rotation, local);
  const from = rotated(rotationTo(local, axis), Across);
  const to = rotated(object.rotation, Across);
  return (Math.atan2(Vec3.dot(Vec3.cross(Vec3(), from, to), axis), Vec3.dot(from, to)) * 180) / Math.PI;
}

/** The rotation of a cut of `shape` whose axis points along `axis`, twisted `twist` degrees about it. */
export function twisted(shape: string, axis: Vec3, twist: number): Clip.Rotation {
  const to = Vec3.normalize(Vec3(), axis);
  const turn = Quat.setAxisAngle(Quat(), to, (twist * Math.PI) / 180);
  const q = Quat.multiply(Quat(), turn, quatOf(rotationTo(shapeAxis(shape), to)));
  return rotationOf(Quat.normalize(q, q));
}

/** A cone's `scale` for its half angle (degrees), and back (the shader's `size.xy`). */
export const coneScale = (angle: number) =>
  Vec3.create(2 * Math.cos((angle * Math.PI) / 180), 2 * Math.sin((angle * Math.PI) / 180), 1);
export const coneAngle = (scale: Vec3) => (Math.atan2(scale[1], scale[0]) * 180) / Math.PI;

function exitDistance(from: Vec3, dir: Vec3, sphere: Sphere3D): number {
  const oc = Vec3.sub(Vec3(), from, sphere.center);
  const b = Vec3.dot(oc, dir);
  const disc = b * b - (Vec3.dot(oc, oc) - sphere.radius * sphere.radius);
  return disc < 0 ? 0 : Math.max(0, -b + Math.sqrt(disc));
}

/**
 * A new cut of `shape` over `target` (the targeted atoms' bounds) in what the representations draw (`drawn`), seen from
 * `view` (toward the camera). A closed shape on a small target is centered on it with some room; on a large one it is
 * pushed toward the camera: a window into it. A plane goes through the center facing the camera; a cylinder is a shaft
 * along the view; a cone opens toward the camera.
 */
export function placeCut(
  shape: CutShape,
  target: Sphere3D,
  view: Vec3,
  drawn: Sphere3D,
  placement: Placement,
): CutObject {
  const { center } = target;
  const r = Math.max(target.radius, placement.minRadius);
  const toward = Vec3.normalize(Vec3(), Vec3.magnitude(view) > 0 ? view : Vec3.create(0, 0, 1));
  const small = target.radius < placement.smallFraction * drawn.radius;
  const front = Math.max(exitDistance(center, toward, drawn), r / 2);
  const window = (size: number) =>
    small
      ? { position: Vec3.clone(center), size: 2 * Math.max(target.radius + placement.room, placement.minRadius) }
      : { position: Vec3.scaleAndAdd(Vec3(), center, toward, 0.85 * r), size };
  const base = { type: shape, invert: false, transform: Mat4.identity() };
  switch (shape) {
    case 'plane':
      return {
        ...base,
        position: Vec3.clone(center),
        rotation: rotationTo(LocalUp, toward),
        scale: Vec3.create(1, 1, 1),
      };
    case 'sphere':
    case 'cube': {
      const w = window(r);
      return {
        ...base,
        position: w.position,
        rotation: shape === 'cube' ? rotationTo(LocalUp, toward) : NoTurn(),
        scale: Vec3.create(w.size, w.size, w.size),
      };
    }
    case 'cylinder':
      return {
        ...base,
        position: Vec3.scaleAndAdd(Vec3(), center, toward, front),
        rotation: rotationTo(LocalUp, toward),
        scale: Vec3.create(r, 2 * front * 1.05, r),
      };
    case 'infiniteCone':
      return {
        ...base,
        position: Vec3.clone(center),
        rotation: rotationTo(ConeOpening, toward),
        scale: coneScale(placement.coneAngle),
      };
  }
}

/** How `clipping.add` places a cut that keeps something: a slab (a box keeping its inside), or around the target (a sphere keeping its inside). */
export type CutPlace = 'slab' | 'around';
export const CutPlaces: readonly CutPlace[] = ['slab', 'around'];
/** The shape each place makes. */
export const PlaceShapes: Readonly<Record<CutPlace, CutShape>> = { slab: 'cube', around: 'sphere' };

/**
 * A cut that keeps a part (inverted: what is outside it is cut away), over `target` in what is `drawn`, seen from
 * `view`. A slab: a box through the target's center facing the viewer, as deep as a small target and its room (else
 * `placement.slab`), as wide as everything drawn from there. Around: a sphere on the target reaching `placement.around`
 * past it.
 */
export function placeKept(
  place: CutPlace,
  target: Sphere3D,
  view: Vec3,
  drawn: Sphere3D,
  placement: Placement,
): CutObject {
  const { center } = target;
  const base = { invert: true, transform: Mat4.identity(), position: Vec3.clone(center) };
  if (place === 'around') {
    const d = 2 * (target.radius + placement.around);
    return { ...base, type: 'sphere', rotation: NoTurn(), scale: Vec3.create(d, d, d) };
  }
  const toward = Vec3.normalize(Vec3(), Vec3.magnitude(view) > 0 ? view : Vec3.create(0, 0, 1));
  const small = target.radius < placement.smallFraction * drawn.radius;
  const depth = small ? Math.max(2 * (target.radius + placement.room), placement.slab) : placement.slab;
  const wide = 2.1 * (drawn.radius + Vec3.distance(center, drawn.center));
  return {
    ...base,
    type: 'cube',
    rotation: rotationTo(LocalUp, toward),
    scale: Vec3.create(Math.max(wide, depth), depth, Math.max(wide, depth)),
  };
}

/**
 * The cut as another shape, what they have in common kept: place, direction, twist, size, flip. A plane or a cone has
 * no size: the new one is `size` across.
 */
export function reshape(object: CutObject, shape: CutShape, size: number, placement: Placement): CutObject {
  if (object.type === shape) return object;
  const axis = rotated(object.rotation, shapeAxis(object.type));
  const sized = object.type === 'sphere' || object.type === 'cube' || object.type === 'cylinder';
  const rotation = twisted(shape, axis, twistOf(object));
  const base = { ...object, type: shape, rotation, position: Vec3.clone(object.position) };
  const s = sized ? object.scale : Vec3.create(size, 2 * size, size);
  switch (shape) {
    case 'plane':
      return { ...base, scale: Vec3.create(1, 1, 1) };
    case 'sphere':
    case 'cube':
      return { ...base, scale: sized ? Vec3.clone(s) : Vec3.create(size, size, size) };
    case 'cylinder':
      return { ...base, scale: Vec3.clone(s) };
    case 'infiniteCone':
      return { ...base, scale: coneScale(placement.coneAngle) };
  }
}

/** Two cuts the same to the eye: shape, flip, place, direction and size, up to `within` Å. */
export function nearlyEqual(a: CutObject, b: CutObject, within: number): boolean {
  if (a.type !== b.type || a.invert !== b.invert) return false;
  if (Vec3.distance(a.position, b.position) > within || Vec3.distance(a.scale, b.scale) > within) return false;
  const axis = shapeAxis(a.type);
  if (Vec3.dot(rotated(a.rotation, axis), rotated(b.rotation, axis)) < 0.999) return false;
  if (a.type === 'cube' || a.type === 'sphere' || a.type === 'cylinder') {
    if (Vec3.dot(rotated(a.rotation, Across), rotated(b.rotation, Across)) < 0.999) return false;
  }
  return true;
}

/** The params with `next` in place of `previous` (appended when absent, removed when `next` is undefined). */
export function withObject(
  params: unknown,
  previous: CutObject | undefined,
  next: CutObject | undefined,
  variant?: Clip.Variant,
): unknown {
  const clip = RepresentationClip.get(params);
  if (!clip) return params;
  const at = previous ? clip.objects.findIndex((o) => RepresentationClip.sameCut(o, previous)) : -1;
  const objects = [...clip.objects];
  if (at >= 0) {
    if (next) objects[at] = next;
    else objects.splice(at, 1);
  } else if (next) objects.push(next);
  return RepresentationClip.set(params, { ...clip, objects, ...(next && variant ? { variant } : {}) });
}
