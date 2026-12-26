/**
 * Copyright (c) 2022-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import type { NctrajFile } from '@molstar/io/reader/nctraj/parser';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Cell } from '@molstar/core/math/geometry/spacegroup/cell';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { Mutable } from '@molstar/core/util/type-helpers';

const isFemtoseconds = (units?: string) => !!units && /^(fs|femtoseconds?)$/i.test(units);

/** Picoseconds by the AMBER convention, also when the unit is not named; a step for no time or a unit not of time. */
function getTimeUnit({ time, timeUnits }: NctrajFile): Time.Unit {
  if (!time) return 'step';
  return !timeUnits || isFemtoseconds(timeUnits) || /^(ps|picoseconds?)$/i.test(timeUnits) ? 'ps' : 'step';
}

export function coordinatesFromNctraj(file: NctrajFile): Task<Coordinates> {
  return Task.create('Parse NCTRAJ', async (ctx) => {
    await ctx.update('Converting to coordinates');

    const unit = getTimeUnit(file);
    const toUnit = unit === 'ps' && isFemtoseconds(file.timeUnits) ? 0.001 : 1;
    const deltaTime = Time(file.deltaTime * toUnit, unit);
    const offsetTime = Time(file.timeOffset * toUnit, unit);

    const frames: Frame[] = [];
    for (let i = 0, il = file.coordinates.length; i < il; ++i) {
      const c = file.coordinates[i];
      const elementCount = c.length / 3;
      const x = new Float32Array(elementCount);
      const y = new Float32Array(elementCount);
      const z = new Float32Array(elementCount);
      for (let j = 0, jl = c.length; j < jl; j += 3) {
        x[j / 3] = c[j];
        y[j / 3] = c[j + 1];
        z[j / 3] = c[j + 2];
      }
      const frame: Mutable<Frame> = {
        elementCount,
        x,
        y,
        z,
        xyzOrdering: { isIdentity: true },
        time: Time(file.time ? file.time[i] * toUnit : i, unit),
      };
      // TODO: handle case where cell_lengths and cell_angles are set, i.e., angles not 90deg
      if (file.cell_lengths) {
        const lengths = file.cell_lengths[i];
        const x = Vec3.scale(Vec3(), Vec3.unitX, lengths[0]);
        const y = Vec3.scale(Vec3(), Vec3.unitY, lengths[1]);
        const z = Vec3.scale(Vec3(), Vec3.unitZ, lengths[2]);
        frame.cell = Cell.fromBasis(x, y, z);
      }
      frames.push(frame);
    }

    return Coordinates.create(frames, deltaTime, offsetTime);
  });
}
