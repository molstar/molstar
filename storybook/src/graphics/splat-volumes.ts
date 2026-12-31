/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Made-up volumes as sums of Gaussians, of any number of splats: the same picture made of more or fewer

import { Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { GaussianSplats } from '@molstar/graphics/geo/geometry/gaussian-splats/gaussian-splats';
import { setSplat } from '@molstar/graphics/geo/geometry/gaussian-splats/splat-data';
import { int32ToFloatBits } from '@molstar/graphics/geo/geometry/center-group';

export const Volumes = {
  cell: 'A cell: filaments, a nucleus, vesicles',
  haze: 'A ball of faint splats',
  needles: 'Three needles: end on, across, askew',
};
export type VolumeKind = keyof typeof Volumes;

export interface Volume {
  /** the geometry, into `prev` where given: a canvas has its own */
  readonly createSplats: (prev?: GaussianSplats) => GaussianSplats;
  /** what a splat is a part of: its name and its channel */
  readonly groups: readonly { name: string; channel: number }[];
}

/** The same numbers every time */
function createRandom(seed: number) {
  return () => (seed = (seed * 16807) % 2147483647) / 2147483647;
}

class Builder {
  readonly groups: { name: string; channel: number }[] = [];
  private readonly arrays;
  private readonly density: Float32Array;
  private n = 0;

  constructor(private readonly count: number) {
    this.arrays = GaussianSplats.createArrays(count);
    this.density = new Float32Array(count * 4);
  }

  add(center: Vec3, scale: Vec3, q: Quat, amplitude: number, group: number) {
    if (this.n >= this.count) return;
    const i = this.n++;
    this.arrays.positionGroup.set([center[0], center[1], center[2], int32ToFloatBits(group)], i * 4);
    const [x, y, z] = scale;
    // the opacity, for splats that cover: the amplitude, at most 1
    setSplat(
      this.arrays.splatData,
      i,
      Math.log(x),
      Math.log(y),
      Math.log(z),
      q[0],
      q[1],
      q[2],
      q[3],
      Math.min(1, amplitude),
    );
    this.density[i * 4 + this.groups[group].channel] = amplitude;
  }

  get(): Volume {
    const { positionGroup, splatData } = this.arrays;
    const { density, n } = this;
    return {
      createSplats: (prev) => GaussianSplats.create(positionGroup, splatData, n, prev, undefined, { density }),
      groups: this.groups,
    };
  }
}

/** Within the unit ball */
function inBall(random: () => number) {
  const v = Vec3();
  do Vec3.set(v, random() * 2 - 1, random() * 2 - 1, random() * 2 - 1);
  while (Vec3.magnitude(v) > 1);
  return v;
}

/** The amplitude of `count` splats of volume `scales` spread over a ball of `radius`, their sum about `value` in it */
function amplitudeIn(radius: number, count: number, scales: number, value: number) {
  return (value * (4 / 3) * Math.PI * radius ** 3) / (count * (2 * Math.PI) ** 1.5 * scales);
}

function addBall(
  b: Builder,
  group: number,
  center: Vec3,
  radius: number,
  count: number,
  value: number,
  random: () => number,
) {
  const size = Math.max(radius * 0.8 * count ** (-1 / 3), radius * 0.04);
  const scale = Vec3();
  const q = Quat();
  for (let i = 0; i < count; ++i) {
    Vec3.set(scale, size * (0.7 + 0.6 * random()), size * (0.7 + 0.6 * random()), size * (0.7 + 0.6 * random()));
    Quat.normalize(q, Quat.set(q, random() - 0.5, random() - 0.5, random() - 0.5, random() - 0.5));
    const at = Vec3.scaleAndAdd(Vec3(), center, inBall(random), radius);
    b.add(at, scale, q, amplitudeIn(radius, count, scale[0] * scale[1] * scale[2], value), group);
  }
}

function makeCell(count: number) {
  const b = new Builder(count);
  const random = createRandom(7);
  const nucleus = b.groups.push({ name: 'nucleus', channel: 1 }) - 1;
  addBall(b, nucleus, Vec3.create(1.5, 0.5, 0), 3.4, Math.floor(count * 0.35), 0.12, random);

  const vesicles = 24;
  for (let i = 0; i < vesicles; ++i) {
    const group = b.groups.push({ name: `vesicle ${i + 1}`, channel: 2 }) - 1;
    const at = Vec3.scale(Vec3(), inBall(random), 7.5);
    addBall(b, group, at, 0.35 + 0.4 * random(), Math.max(1, Math.floor((count * 0.15) / vesicles)), 0.8, random);
  }

  const filaments = 36;
  const each = Math.max(2, Math.floor((count * 0.5) / filaments));
  const q = Quat();
  for (let i = 0; i < filaments; ++i) {
    const group = b.groups.push({ name: `filament ${i + 1}`, channel: 0 }) - 1;
    // from about the nucleus outward, bending
    const p = Vec3.scale(Vec3(), inBall(random), 4);
    const dir = Vec3.normalize(Vec3(), inBall(random));
    const bend = Vec3.scale(Vec3(), inBall(random), 0.09);
    const length = 9 + 5 * random();
    const step = length / each;
    // no longer than what bends
    const along = Math.max(step * 0.8, 0.08);
    const amplitude = (0.9 * step) / (Math.sqrt(2 * Math.PI) * along);
    for (let k = 0; k < each; ++k) {
      Vec3.normalize(dir, Vec3.scaleAndAdd(dir, dir, bend, step));
      Vec3.scaleAndAdd(p, p, dir, step);
      Quat.rotationTo(q, Vec3.unitX, dir);
      b.add(p, Vec3.create(along, 0.09, 0.09), q, amplitude, group);
    }
  }
  return b.get();
}

function makeHaze(count: number) {
  const b = new Builder(count);
  b.groups.push({ name: 'haze', channel: 0 }, { name: 'core', channel: 2 });
  const random = createRandom(3);
  addBall(b, 0, Vec3(), 7, Math.floor(count * 0.9), 0.05, random);
  addBall(b, 1, Vec3.create(2, 0, -2), 2, Math.floor(count * 0.1), 0.2, random);
  return b.get();
}

function makeNeedles() {
  const b = new Builder(3);
  b.groups.push({ name: 'end on', channel: 0 }, { name: 'across', channel: 1 }, { name: 'askew', channel: 2 });
  const scale = Vec3.create(0.7, 0.7, 4);
  const about = (axis: Vec3, angle: number) => Quat.setAxisAngle(Quat(), axis, angle);
  b.add(Vec3.create(-5, 0, 0), scale, Quat.identity(), 0.2, 0);
  b.add(Vec3.create(0, 0, 0), scale, about(Vec3.unitX, Math.PI / 2), 0.2, 1);
  b.add(Vec3.create(5, 0, 0), scale, about(Vec3.unitX, Math.PI / 4), 0.2, 2);
  return b.get();
}

let last: { key: string; volume: Volume } | undefined;

/** The volume of `kind` of about `count` splats, kept until another is asked */
export function makeVolume(kind: VolumeKind, count: number): Volume {
  const key = `${kind} ${count}`;
  if (last?.key !== key) {
    last = { key, volume: kind === 'cell' ? makeCell(count) : kind === 'haze' ? makeHaze(count) : makeNeedles() };
  }
  return last.volume;
}
