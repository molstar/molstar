/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the clipping commands take and answer (plugin › Tools › Clipping): a cut's params and their check, what
// `clipping.list` and `.representations` answer, a drawing's options, and the helpers the commands share.

import { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { StateObjectCell } from '@molstar/core/state';
import { UUID } from '@molstar/core/util/uuid';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  ClipVolumesParams,
  type ClipVolumesProps,
  ClipVolumesShape3D,
  ClipVolumesTag,
  clipVolumeTag,
} from '@molstar/plugin/state/transforms/shape/clip-volumes';
import { ShapeRepresentation3D } from '@molstar/plugin/state/transforms/shape/representation';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { type CutShape, CutShapes } from './cuts.js';

/** What a cut is made or changed by; each part optional on `clipping.update` (only what is given changes). */
export interface CutParams {
  shape?: CutShape;
  invert?: boolean;
  /** Where its center (a plane's point) is. */
  position?: readonly number[];
  /** Which way its axis points (a plane's normal, a cylinder's axis, a cone's opening): turned there by the shortest turn. */
  normal?: readonly number[];
  /** `normal`'s older name. */
  direction?: readonly number[];
  /** Its whole rotation: an axis and degrees (`normal` over it). */
  rotation?: { readonly axis: readonly number[]; readonly angle: number };
  /** Degrees about its axis, after `normal`. */
  twist?: number;
  /** Its three sizes (Å): an ellipsoid's diameters, a box's edges, a cylinder's (diameter, height, diameter across). */
  scale?: readonly number[];
  /** Every size at once: a sphere's or box's side, a cylinder's diameters; a plane or a cone has none. */
  size?: number;
  /** A cone's half angle (degrees, 1 to 89). */
  angle?: number;
  /** The representation cells it cuts; default those of the target's structures. */
  representations?: readonly Ref[];
}

/**
 * A representation a cut can be on: its ref, its type, its name ("Cartoon of Polymer"), and its type's name as the
 * registry gives it ("Cartoon"; a view lists types by it, never by the id).
 */
export interface ClippableInfo {
  ref: Ref;
  type: string;
  label: string;
  typeLabel: string;
}

/** How a cut is drawn (the engine's clip volumes shape's options, its tags the cut's). */
export type CutDrawing = Partial<Omit<ClipVolumesProps, 'tags'>>;

/** A cut as `clipping.list` answers: its number, shape and place, what it cuts, whether drawn, its atoms kept whole. */
export interface CutInfo {
  ref: Ref;
  /** 1-based, in tree order. */
  index: number;
  label: string;
  shape: CutShape;
  invert: boolean;
  position: readonly number[];
  /** Where its axis points. */
  normal: readonly number[];
  twist: number;
  scale: readonly number[];
  /** A cone's half angle. */
  angle?: number;
  representations: readonly Ref[];
  drawn: boolean;
  /** How it is drawn, while it is. */
  drawing?: Omit<ClipVolumesProps, 'tags'>;
  kept: number;
}

export const ShapeLabels: Readonly<Record<CutShape, string>> = {
  plane: 'Plane',
  sphere: 'Sphere',
  cube: 'Box',
  cylinder: 'Cylinder',
  infiniteCone: 'Cone',
};

export const newTag = () => `clip-${UUID.create22()}`;
export const vec = (v: readonly number[]) => Vec3.create(v[0], v[1], v[2]);

/** The representations' bounds, as they are drawn (their render objects); undefined with nothing drawn. */
export function drawnSphere(cells: readonly StateObjectCell[]): Sphere3D | undefined {
  let out: Sphere3D | undefined;
  for (const cell of cells) {
    const repr = (cell.obj?.data as { repr?: { renderObjects: readonly { values: any }[] } } | undefined)?.repr;
    for (const ro of repr?.renderObjects ?? []) {
      const s = ro.values.boundingSphere?.ref.value as Sphere3D | undefined;
      if (!s || s.radius <= 0) continue;
      out = out ? Sphere3D.expandBySphere(Sphere3D(), out, s) : Sphere3D.clone(s);
    }
  }
  return out;
}

/** Vectors three finite numbers (a size positive, a direction not of length 0), angles finite: else `bad-params`. */
export function checkParams(p: CutParams) {
  const bad = (field: string, message: string) =>
    codedError('struct.clipping.bad-params', message, undefined, undefined, { field });
  const three = (name: string, v: readonly number[] | undefined, kind?: 'size' | 'direction') => {
    if (v === undefined) return;
    if (!Array.isArray(v) || v.length !== 3 || !v.every((x) => Number.isFinite(x)))
      throw bad(name, `${name} takes three numbers`);
    if (kind === 'size' && !v.every((x) => x > 0)) throw bad(name, `${name} takes three sizes above 0`);
    if (kind === 'direction' && Math.hypot(v[0], v[1], v[2]) < 1e-9)
      throw bad(name, `A ${name} of length 0 has no direction`);
  };
  if (p.shape !== undefined && !CutShapes.includes(p.shape)) {
    throw codedError('struct.clipping.no-shape', `No cut shape '${p.shape}'`, undefined, undefined, {
      shapes: CutShapes,
    });
  }
  three('position', p.position);
  three('normal', p.normal, 'direction');
  three('direction', p.direction, 'direction');
  three('rotation.axis', p.rotation?.axis, 'direction');
  three('scale', p.scale, 'size');
  if (p.rotation && !Number.isFinite(p.rotation.angle)) throw bad('rotation.angle', 'rotation.angle takes degrees');
  if (p.twist !== undefined && !Number.isFinite(p.twist)) throw bad('twist', 'twist takes degrees');
  if (p.size !== undefined && !(Number.isFinite(p.size) && p.size > 0)) throw bad('size', 'size takes a size above 0');
  if (p.angle !== undefined && !(p.angle >= 1 && p.angle <= 89)) throw bad('angle', 'angle takes 1 to 89 degrees');
}

/** A drawing's options as the params check them (its tags the cut's). */
export const { tags: _tags, ...DrawingParams } = ClipVolumesParams;

/** A cut's drawing under `host`: the engine's clip volumes shape of the cut's objects, by its tag. */
export function draw(
  b: ReturnType<StructFeatureContext['engine']['build']>,
  host: Ref,
  tag: string,
  options: CutDrawing = {},
) {
  b.to(host)
    .apply(
      ClipVolumesShape3D,
      { ...PD.getDefaultValues(ClipVolumesParams), ...options, tags: [tag] },
      { tags: [ClipVolumesTag, clipVolumeTag(tag)] },
    )
    .apply(ShapeRepresentation3D, {}, { tags: [ClipVolumesTag] });
}
