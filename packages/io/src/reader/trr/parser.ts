/**
 * Copyright (c) 2022-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Adapted from NGL.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import { ReaderResult as Result } from '../result.js';

export interface TrrFrame {
  count: number;
  /** Å */
  x: Float32Array;
  y: Float32Array;
  z: Float32Array;
  /** Å/ps, when the frame has them */
  velocities?: { vx: Float32Array; vy: Float32Array; vz: Float32Array };
  /** kcal/mol/Å, when the frame has them */
  forces?: { fx: Float32Array; fy: Float32Array; fz: Float32Array };
}

export interface TrrFile {
  frames: TrrFrame[];
  /** Per frame; undefined for a frame without a box */
  boxes: (number[] | undefined)[];
  /** Per frame, in picoseconds */
  times: number[];
  timeOffset: number;
  deltaTime: number;
}

/** 1 kJ/mol/nm (GROMACS's unit of force) in kcal/mol/Å */
const KjPerNmInKcalPerA = 1 / 41.84;

/** A block of three numbers an atom by component, times `scale`; the file's bytes stay as they are, not swapped in place. */
function readVectors(dv: DataView, offset: number, natoms: number, floatSize: number, scale: number) {
  const x = new Float32Array(natoms);
  const y = new Float32Array(natoms);
  const z = new Float32Array(natoms);
  if (floatSize === 8) {
    for (let i = 0; i < natoms; ++i) {
      x[i] = dv.getFloat64(offset) * scale;
      y[i] = dv.getFloat64(offset + 8) * scale;
      z[i] = dv.getFloat64(offset + 16) * scale;
      offset += 24;
    }
  } else {
    for (let i = 0; i < natoms; ++i) {
      x[i] = dv.getFloat32(offset) * scale;
      y[i] = dv.getFloat32(offset + 4) * scale;
      z[i] = dv.getFloat32(offset + 8) * scale;
      offset += 12;
    }
  }
  return [x, y, z];
}

async function parseInternal(data: Uint8Array) {
  // https://github.com/gromacs/gromacs/blob/master/src/gromacs/fileio/trrio.cpp

  const dv = new DataView(data.buffer, data.byteOffset, data.byteLength);

  const f: TrrFile = {
    frames: [],
    boxes: [],
    times: [],
    timeOffset: 0,
    deltaTime: 0,
  };
  const coordinates = f.frames;
  const boxes = f.boxes;
  const times = f.times;

  let offset = 0;

  while (true) {
    // const magicnum = dv.getInt32(offset)
    // const i1 = dv.getFloat32(offset + 4)
    offset += 8;

    const versionSize = dv.getInt32(offset);
    offset += 4;
    offset += versionSize;

    // const irSize = dv.getInt32(offset)
    // const eSize = dv.getInt32(offset + 4)
    const boxSize = dv.getInt32(offset + 8);
    const virSize = dv.getInt32(offset + 12);
    const presSize = dv.getInt32(offset + 16);
    // const topSize = dv.getInt32(offset + 20)
    // const symSize = dv.getInt32(offset + 24)
    const coordSize = dv.getInt32(offset + 28);
    const velocitySize = dv.getInt32(offset + 32);
    const forceSize = dv.getInt32(offset + 36);
    const natoms = dv.getInt32(offset + 40);
    // const step = dv.getInt32(offset + 44)
    // const nre = dv.getInt32(offset + 48)
    offset += 52;

    // the size of a number, from the first block the record has (GROMACS's `nFloatSize`): a run may have no box
    const floatSize = boxSize ? boxSize / 9 : (coordSize || velocitySize || forceSize) / (natoms * 3);
    if (floatSize !== 4 && floatSize !== 8) throw new Error('cannot tell the precision of the TRR file');

    const time = floatSize === 8 ? dv.getFloat64(offset) : dv.getFloat32(offset);
    // const lambda = floatSize === 8 ? dv.getFloat64(offset + 8) : dv.getFloat32(offset + 4)
    offset += 2 * floatSize;

    let box: Float32Array | undefined;
    if (boxSize) {
      box = new Float32Array(9);
      if (floatSize === 8) {
        for (let i = 0; i < 9; ++i) {
          box[i] = dv.getFloat64(offset) * 10;
          offset += 8;
        }
      } else {
        for (let i = 0; i < 9; ++i) {
          box[i] = dv.getFloat32(offset) * 10;
          offset += 4;
        }
      }
    }

    // ignore, unused
    offset += virSize;

    // ignore, unused
    offset += presSize;

    // a record without positions (velocities or forces saved more often) is no frame: its time and box go with it
    if (coordSize) {
      const [x, y, z] = readVectors(dv, offset, natoms, floatSize, 10);
      const frame: TrrFrame = { count: natoms, x, y, z };
      if (velocitySize) {
        const [vx, vy, vz] = readVectors(dv, offset + coordSize, natoms, floatSize, 10);
        frame.velocities = { vx, vy, vz };
      }
      if (forceSize) {
        const [fx, fy, fz] = readVectors(dv, offset + coordSize + velocitySize, natoms, floatSize, KjPerNmInKcalPerA);
        frame.forces = { fx, fy, fz };
      }
      coordinates.push(frame);
      boxes.push(box as number[] | undefined);
      times.push(time);
    }
    offset += coordSize + velocitySize + forceSize;

    if (offset >= data.byteLength) break;
  }

  if (times.length >= 1) {
    f.timeOffset = times[0];
  }
  if (times.length >= 2) {
    f.deltaTime = times[1] - times[0];
  }

  return f;
}

export function parseTrr(data: Uint8Array) {
  return Task.create<Result<TrrFile>>('Parse TRR', async (ctx) => {
    try {
      ctx.update({ canAbort: true, message: 'Parsing trajectory...' });
      const file = await parseInternal(data);
      return Result.success(file);
    } catch (e) {
      return Result.error('' + e);
    }
  });
}
