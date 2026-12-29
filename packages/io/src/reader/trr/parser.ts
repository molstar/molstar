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

/** What a TRR record's header says, and where the record lies (bytes from the start of the data). */
interface RecordInfo {
  natoms: number;
  floatSize: 4 | 8;
  time: number;
  /** Sizes in bytes, 0 for a block the record does not have */
  boxSize: number;
  coordSize: number;
  velocitySize: number;
  forceSize: number;
  box: number;
  coords: number;
  end: number;
}

/**
 * Reads the header at `offset` and checks it, before anything is allocated. Undefined when the data ends inside the
 * record; throws when what is there cannot be a record.
 */
function readRecordInfo(dv: DataView, offset: number): RecordInfo | undefined {
  const isWithin = (end: number) => end <= dv.byteLength;

  if (!isWithin(offset + 4)) return;
  const magic = dv.getInt32(offset);
  if (magic !== 1993) throw new Error(`its magic number is ${magic}, not 1993`);

  // the version's length twice, with its closing zero and without (12: `GMX_trn_file`), then the version
  if (!isWithin(offset + 12)) return;
  const versionSize = dv.getUint32(offset + 8);
  if (versionSize > 256) throw new Error(`its version is ${versionSize} characters long`);
  offset += 12 + versionSize;

  if (!isWithin(offset + 52)) return;
  // unsigned: positions of more than 89 million atoms in double precision are over 2 GB
  const size = (i: number) => dv.getUint32(offset + i * 4);
  // GROMACS writes none of these, nor says where they would be
  if (size(0) || size(1) || size(5) || size(6)) throw new Error('it has blocks a TRR record does not have');
  const boxSize = size(2);
  const virSize = size(3);
  const presSize = size(4);
  const coordSize = size(7);
  const velocitySize = size(8);
  const forceSize = size(9);
  const natoms = dv.getInt32(offset + 40);
  // const step = dv.getInt32(offset + 44)
  // const nre = dv.getInt32(offset + 48)
  offset += 52;
  if (natoms < 0) throw new Error(`its atom count is ${natoms}`);

  // the size of a number, from the first block the record has (GROMACS's `nFloatSize`): a run may have no box
  const floatSize = boxSize ? boxSize / 9 : (coordSize || velocitySize || forceSize) / (natoms * 3);
  if (floatSize !== 4 && floatSize !== 8) throw new Error('its sizes do not tell its precision');
  for (const s of [virSize, presSize]) {
    if (s !== 0 && s !== 9 * floatSize) throw new Error(`the size of a 3 × 3 matrix is ${s} bytes`);
  }
  for (const s of [coordSize, velocitySize, forceSize]) {
    if (s !== 0 && s !== natoms * 3 * floatSize)
      throw new Error(`the size of a block is ${s} bytes for ${natoms} atoms`);
  }

  const box = offset + 2 * floatSize;
  const coords = box + boxSize + virSize + presSize;
  const end = coords + coordSize + velocitySize + forceSize;
  if (!isWithin(end)) return;

  const time = floatSize === 8 ? dv.getFloat64(offset) : dv.getFloat32(offset);
  // const lambda = floatSize === 8 ? dv.getFloat64(offset + 8) : dv.getFloat32(offset + 4)
  return { natoms, floatSize, time, boxSize, coordSize, velocitySize, forceSize, box, coords, end };
}

/** The record's box in Å, undefined when it has none. */
function readBox(dv: DataView, { box: offset, boxSize, floatSize }: RecordInfo) {
  if (!boxSize) return;
  const box = new Float32Array(9);
  for (let i = 0; i < 9; ++i) {
    box[i] = (floatSize === 8 ? dv.getFloat64(offset + i * 8) : dv.getFloat32(offset + i * 4)) * 10;
  }
  return box as unknown as number[];
}

/** The record's positions, velocities and forces; undefined when it has no positions. */
function readFrame(dv: DataView, record: RecordInfo): TrrFrame | undefined {
  const { natoms, floatSize, coords, coordSize, velocitySize, forceSize } = record;
  if (!coordSize) return;
  const [x, y, z] = readVectors(dv, coords, natoms, floatSize, 10);
  const frame: TrrFrame = { count: natoms, x, y, z };
  if (velocitySize) {
    const [vx, vy, vz] = readVectors(dv, coords + coordSize, natoms, floatSize, 10);
    frame.velocities = { vx, vy, vz };
  }
  if (forceSize) {
    const [fx, fy, fz] = readVectors(dv, coords + coordSize + velocitySize, natoms, floatSize, KjPerNmInKcalPerA);
    frame.forces = { fx, fy, fz };
  }
  return frame;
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
  const { frames, boxes, times } = f;
  const warnings: string[] = [];

  let offset = 0;
  let count = 0;

  do {
    count++;
    try {
      const record = readRecordInfo(dv, offset);
      if (!record) {
        if (frames.length === 0) throw new Error('the file ends inside it');
        warnings.push(`The file ends inside record ${count}, which is left out.`);
        break;
      }
      // a record without positions (velocities or forces saved more often) is no frame: its time and box go with it
      const frame = readFrame(dv, record);
      if (frame) {
        frames.push(frame);
        boxes.push(readBox(dv, record));
        times.push(record.time);
      }
      offset = record.end;
    } catch (e) {
      throw new Error(`Cannot read TRR record ${count} (at byte ${offset}): ${e.message}`);
    }
  } while (offset < data.byteLength);

  if (times.length >= 1) {
    f.timeOffset = times[0];
  }
  if (times.length >= 2) {
    f.deltaTime = times[1] - times[0];
  }

  return { file: f, warnings };
}

export function parseTrr(data: Uint8Array) {
  return Task.create<Result<TrrFile>>('Parse TRR', async (ctx) => {
    try {
      ctx.update({ canAbort: true, message: 'Parsing trajectory...' });
      const { file, warnings } = await parseInternal(data);
      return Result.success(file, warnings);
    } catch (e) {
      return Result.error('' + e);
    }
  });
}
