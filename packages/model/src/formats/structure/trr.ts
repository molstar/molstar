/**
 * Copyright (c) 2022-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import type { TrrFile } from '@molstar/io/reader/trr/parser';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Cell } from '@molstar/core/math/geometry/spacegroup/cell';
import { Vec3 } from '@molstar/core/math/linear-algebra';

export function coordinatesFromTrr(file: TrrFile): Task<Coordinates> {
  return Task.create('Parse TRR', async (ctx) => {
    await ctx.update('Converting to coordinates');

    const deltaTime = Time(file.deltaTime, 'ps');
    const offsetTime = Time(file.timeOffset, deltaTime.unit);

    const frames: Frame[] = [];
    for (let i = 0, il = file.frames.length; i < il; ++i) {
      const box = file.boxes[i];
      frames.push({
        elementCount: file.frames[i].count,
        ...(box
          ? {
              cell: Cell.fromBasis(
                Vec3.fromArray(Vec3(), box, 0),
                Vec3.fromArray(Vec3(), box, 3),
                Vec3.fromArray(Vec3(), box, 6),
              ),
            }
          : {}),
        x: file.frames[i].x,
        y: file.frames[i].y,
        z: file.frames[i].z,
        velocities: file.frames[i].velocities,
        forces: file.frames[i].forces,
        xyzOrdering: { isIdentity: true },
        time: Time(file.times[i], 'ps'),
      });
    }

    return Coordinates.create(frames, deltaTime, offsetTime);
  });
}
