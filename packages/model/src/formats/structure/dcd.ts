/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import type { DcdFile } from '@molstar/io/reader/dcd/parser';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { degToRad, halfPI } from '@molstar/core/math/misc';
import { Cell } from '@molstar/core/math/geometry/spacegroup/cell';
import type { Mutable } from '@molstar/core/util/type-helpers';
import { EPSILON, equalEps } from '@molstar/core/math/linear-algebra/3d/common';

/** The time unit of a DCD's header (AKMA: Å, kcal/mol, amu) in picoseconds: 1 ps is 20.4548 of them. */
const AkmaTimeInPs = 1 / 20.45482949774598;

export function coordinatesFromDcd(dcdFile: DcdFile): Task<Coordinates> {
  return Task.create('Parse DCD', async (ctx) => {
    await ctx.update('Converting to coordinates');

    const { header } = dcdFile;

    // DELTA is the integration step; frames are NSAVC steps apart, the first at step ISTART
    const stepTime = header.DELTA ? Time(header.DELTA * AkmaTimeInPs, 'ps') : Time(1, 'step');
    const stepsPerFrame = header.NSAVC > 0 ? header.NSAVC : 1;
    const deltaTime = Time(stepsPerFrame * stepTime.value, stepTime.unit);
    const offsetTime = Time(header.ISTART * stepTime.value, stepTime.unit);

    const frames: Frame[] = [];
    for (let i = 0, il = dcdFile.frames.length; i < il; ++i) {
      const dcdFrame = dcdFile.frames[i];
      const frame: Mutable<Frame> = {
        elementCount: dcdFrame.elementCount,
        time: Time((header.ISTART + i * stepsPerFrame) * stepTime.value, stepTime.unit),
        // the step it was saved at: the first saved step, then every NSAVC steps (NAMD's and CHARMM's header)
        ...(header.NSAVC > 0 ? { step: header.ISTART + i * header.NSAVC } : {}),

        x: dcdFrame.x,
        y: dcdFrame.y,
        z: dcdFrame.z,

        xyzOrdering: { isIdentity: true },
      };

      if (dcdFrame.cell) {
        // this is not standardized, using heuristics to handle variants
        // the six values are A, gamma, B, beta, alpha, C (angles in degrees or as cosines), or a basis
        const c = dcdFrame.cell;
        if (c[1] >= -1 && c[1] <= 1 && c[3] >= -1 && c[3] <= 1 && c[4] >= -1 && c[4] <= 1) {
          frame.cell = Cell.create(
            Vec3.create(c[0], c[2], c[5]),
            Vec3.create(
              degToRad(90 - (Math.asin(c[4]) * 90) / halfPI),
              degToRad(90 - (Math.asin(c[3]) * 90) / halfPI),
              degToRad(90 - (Math.asin(c[1]) * 90) / halfPI),
            ),
          );
        } else if (
          c[0] < 0 ||
          c[1] < 0 ||
          c[2] < 0 ||
          c[3] < 0 ||
          c[4] < 0 ||
          c[5] < 0 ||
          c[3] > 180 ||
          c[4] > 180 ||
          c[5] > 180
        ) {
          frame.cell = Cell.fromBasis(
            Vec3.create(c[0], c[1], c[3]),
            Vec3.create(c[1], c[2], c[4]),
            Vec3.create(c[3], c[4], c[5]),
          );
        } else {
          frame.cell = Cell.create(
            Vec3.create(c[0], c[2], c[5]),
            // interpret angles very close to 0 as 90 deg
            Vec3.create(
              degToRad(equalEps(c[4], 0, EPSILON) ? 90 : c[4]),
              degToRad(equalEps(c[3], 0, EPSILON) ? 90 : c[3]),
              degToRad(equalEps(c[1], 0, EPSILON) ? 90 : c[1]),
            ),
          );
        }
      }
      frames.push(frame);
    }

    return Coordinates.create(frames, deltaTime, offsetTime);
  });
}
