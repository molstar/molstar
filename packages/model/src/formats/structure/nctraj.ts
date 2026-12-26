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
import { degToRad } from '@molstar/core/math/misc';
import type { Mutable } from '@molstar/core/util/type-helpers';

const isFemtoseconds = (units?: string) => !!units && /^(fs|femtoseconds?)$/i.test(units);

/** Picoseconds by the AMBER convention, also when the unit is not named; a step for no time or a unit not of time. */
function getTimeUnit({ time, timeUnits }: NctrajFile): Time.Unit {
  if (!time) return 'step';
  return !timeUnits || isFemtoseconds(timeUnits) || /^(ps|picoseconds?)$/i.test(timeUnits) ? 'ps' : 'step';
}

const EvInKcalPerMol = 23.0605;

/** Vectors one after another as an array per component, times `scale` */
function byComponent(values: ArrayLike<number>, scale: number) {
  const count = values.length / 3;
  const x = new Float32Array(count);
  const y = new Float32Array(count);
  const z = new Float32Array(count);
  for (let i = 0; i < count; i++) {
    x[i] = values[i * 3] * scale;
    y[i] = values[i * 3 + 1] * scale;
    z[i] = values[i * 3 + 2] * scale;
  }
  return [x, y, z];
}

export function coordinatesFromNctraj(file: NctrajFile): Task<Coordinates> {
  return Task.create('Parse NCTRAJ', async (ctx) => {
    await ctx.update('Converting to coordinates');

    const unit = getTimeUnit(file);
    const toUnit = unit === 'ps' && isFemtoseconds(file.timeUnits) ? 0.001 : 1;
    const deltaTime = Time(file.deltaTime * toUnit, unit);
    const offsetTime = Time(file.timeOffset * toUnit, unit);

    // AMBER's units are the frame's; LAMMPS names its style's: `real` has Å/fs, `metal` eV/Å
    const velocityScale = /\/(fs|femtoseconds?)$/i.test(file.velocityUnits ?? '') ? 1000 : 1;
    const forceScale = /^eV\//i.test(file.forceUnits ?? '') ? EvInKcalPerMol : 1;

    const frames: Frame[] = [];
    for (let i = 0, il = file.coordinates.length; i < il; ++i) {
      const c = file.coordinates[i];
      const elementCount = c.length / 3;
      const [x, y, z] = byComponent(c, 1);
      const frame: Mutable<Frame> = {
        elementCount,
        x,
        y,
        z,
        xyzOrdering: { isIdentity: true },
        time: Time(file.time ? file.time[i] * toUnit : i, unit),
      };
      if (file.velocities) {
        const [vx, vy, vz] = byComponent(file.velocities[i], velocityScale);
        frame.velocities = { vx, vy, vz };
      }
      if (file.forces) {
        const [fx, fy, fz] = byComponent(file.forces[i], forceScale);
        frame.forces = { fx, fy, fz };
      }
      const lengths = file.cell_lengths?.[i];
      // a run without a box may be written with lengths of 0
      if (lengths && lengths[0] > 0 && lengths[1] > 0 && lengths[2] > 0) {
        const angles = file.cell_angles?.[i];
        // alpha, beta, gamma in degrees; 90 when missing or 0
        const angle = (k: number) => degToRad(angles?.[k] || 90);
        frame.cell = Cell.create(
          Vec3.create(lengths[0], lengths[1], lengths[2]),
          Vec3.create(angle(0), angle(1), angle(2)),
        );
      }
      frames.push(frame);
    }

    return Coordinates.create(frames, deltaTime, offsetTime);
  });
}
