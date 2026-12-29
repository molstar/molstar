/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { Cell } from '@molstar/core/math/geometry/spacegroup/cell';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { parseGRO } from '@molstar/io/reader/gro/parser';
import { trajectoryFromGRO } from '@molstar/model/formats/structure/gro';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Model } from '../model.js';
import { ModelPeriodicity } from '../periodic.js';

// How many frames made whole are kept: a budget of atoms (model.md §4 "Periodic frames")

/** `frameCount` frames of `atomCount` waters' oxygens in a cube of 100 Å */
async function framesOf(atomCount: number, frameCount: number): Promise<Model[]> {
  const lines = ['waters', `${atomCount}`];
  for (let i = 0; i < atomCount; i++) {
    const n = String((i % 99999) + 1).padStart(5);
    lines.push(`${n}SOL     OW${n}   1.000   1.000   1.000`);
  }
  lines.push('10.0 10.0 10.0', '');
  const parsed = await parseGRO(lines.join('\n')).run();
  if (parsed.isError) throw new Error(parsed.message);
  const topology = (await trajectoryFromGRO(parsed.result).run()).representative;
  const frames: Frame[] = [];
  for (let k = 0; k < frameCount; k++) {
    frames.push({
      elementCount: atomCount,
      time: Time(k, 'step'),
      x: new Float32Array(atomCount).fill(k),
      y: new Float32Array(atomCount),
      z: new Float32Array(atomCount),
      xyzOrdering: { isIdentity: true },
      cell: Cell.create(Vec3.create(100, 100, 100), Vec3.create(Math.PI / 2, Math.PI / 2, Math.PI / 2)),
    });
  }
  const trajectory = Model.trajectoryFromModelAndCoordinates(
    topology,
    Coordinates.create(frames, Time(1, 'step'), Time(0, 'step')),
  );
  return Array.from({ length: trajectory.frameCount }, (_, i) => trajectory.getFrameAtIndex(i) as Model);
}

/** Frames `0 … count - 1` made (whole, or in the box) */
function make(frames: Model[], count: number, mode = ModelPeriodicity.Whole) {
  return frames.slice(0, count).map((f) => ModelPeriodicity.apply(f, mode));
}

afterEach(() => ModelPeriodicity.setFrameBudget(ModelPeriodicity.DefaultFrameBudget));

describe('the frames made whole that are kept', () => {
  it('are bounded by their atoms: fewer than 16 of a large system', async () => {
    // 400,000 atoms by default: 13 frames of 30,000
    const frames = await framesOf(30_000, 14);
    const made = make(frames, 13);
    expect(ModelPeriodicity.makeWhole(frames[0])).toBe(made[0]);
    ModelPeriodicity.makeWhole(frames[13]);
    // frame 0 was asked last: frame 1 is the one that went
    expect(ModelPeriodicity.makeWhole(frames[0])).toBe(made[0]);
    expect(ModelPeriodicity.makeWhole(frames[1])).not.toBe(made[1]);
  });

  it('count every mode made of a frame', async () => {
    const frames = await framesOf(10, 4);
    ModelPeriodicity.setFrameBudget(60);
    // whole and in the box: 20 atoms a frame, three frames
    const made = make(frames, 3, ModelPeriodicity.InBox);
    ModelPeriodicity.apply(frames[3], ModelPeriodicity.InBox);
    expect(ModelPeriodicity.apply(frames[1], ModelPeriodicity.InBox)).toBe(made[1]);
    expect(ModelPeriodicity.apply(frames[0], ModelPeriodicity.InBox)).not.toBe(made[0]);
  });

  it('are at least two source frames, whatever the budget', async () => {
    const frames = await framesOf(10, 3);
    ModelPeriodicity.setFrameBudget(0);
    const made = make(frames, 2, ModelPeriodicity.InBox);
    expect(ModelPeriodicity.apply(frames[0], ModelPeriodicity.InBox)).toBe(made[0]);
    ModelPeriodicity.apply(frames[2], ModelPeriodicity.InBox);
    expect(ModelPeriodicity.apply(frames[0], ModelPeriodicity.InBox)).toBe(made[0]);
    expect(ModelPeriodicity.apply(frames[1], ModelPeriodicity.InBox)).not.toBe(made[1]);
  });

  it('are at most 16 source frames, whatever the budget', async () => {
    const frames = await framesOf(10, 17);
    ModelPeriodicity.setFrameBudget(Infinity);
    const made = make(frames, 17);
    expect(ModelPeriodicity.makeWhole(frames[1])).toBe(made[1]);
    expect(ModelPeriodicity.makeWhole(frames[0])).not.toBe(made[0]);
  });

  it('refuses a budget that is no number of atoms', () => {
    for (const atoms of [-1, NaN, '10' as any]) expect(() => ModelPeriodicity.setFrameBudget(atoms)).toThrow();
  });
});
