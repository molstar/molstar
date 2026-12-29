/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Adapted from NGL.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type RuntimeContext, Task } from '@molstar/core/task';
import { ReaderResult as Result } from '../result.js';

export interface XtcFile {
  frames: { count: number; x: Float32Array; y: Float32Array; z: Float32Array }[];
  boxes: number[][];
  times: number[];
  timeOffset: number;
  deltaTime: number;
}

const MagicInts = new Uint32Array([
  0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 101, 128, 161, 203, 256, 322, 406, 512, 645,
  812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501, 8192, 10321, 13003, 16384, 20642, 26007, 32768, 41285,
  52015, 65536, 82570, 104031, 131072, 165140, 208063, 262144, 330280, 416127, 524287, 660561, 832255, 1048576, 1321122,
  1664510, 2097152, 2642245, 3329021, 4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
]);
const FirstIdx = 9;
const LastIdx = MagicInts.length - 1;

/** A frame of up to this many atoms has their coordinates as plain floats. */
const MaxPlainAtoms = 9;
/** Bytes before a plain frame's coordinates: the magic number, atoms, step, time and box, then the count again */
const PlainHeaderSize = 56;

/** Zeros after a frame's bytes, more than an atom and its run take (102 bits, then 10 of 72): one check a run is enough. */
const Padding = 128;

/** Reads numbers of any bits, the highest first, from the bytes of a frame. */
class BitReader {
  private readonly view: DataView;
  private at = 0;
  /** Bits of the byte at `at` already read, below 8 */
  private bit = 0;

  /** The numbers `readThree` read */
  a = 0;
  b = 0;
  c = 0;

  /** `bytes` end with `Padding` */
  constructor(private readonly bytes: Uint8Array) {
    this.view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  }

  get isPastEnd() {
    return this.at + (this.bit > 0 ? 1 : 0) > this.bytes.length - Padding;
  }

  /** A number of `count` (1 to 32) bits */
  read(count: number) {
    const { at, bit } = this;
    const next = (this.view.getUint32(at) << bit) | (this.bytes[at + 4] >>> (8 - bit));
    const end = bit + count;
    this.at = at + (end >> 3);
    this.bit = end & 7;
    return next >>> (32 - count);
  }

  /** A number of `count` (1 to 32) bits written lowest byte first; the last byte has the bits left, 1 to 8. */
  private readLowFirst(count: number) {
    const lastAt = (count - 1) & 24;
    const v = this.read(count) << (32 - count);
    const swapped = (v << 24) | ((v & 0xff00) << 8) | ((v >>> 8) & 0xff00) | (v >>> 24);
    const last = (swapped >>> lastAt) >>> (lastAt + 8 - count);
    return ((swapped & ((1 << lastAt) - 1)) | (last << lastAt)) >>> 0;
  }

  /** Reads `a`, `b` and `c`, written as one number of `count` (up to 72) bits: `(a * sizeB + b) * sizeC + c`. */
  readThree(count: number, sizeB: number, sizeC: number) {
    let v = this.readLowFirst(Math.min(count, 32));
    if (count > 53) return this.readThreeLarge(v, count - 32, sizeB, sizeC);
    // exact in a double, and so are the quotients rounded down
    if (count > 32) v += this.readLowFirst(count - 32) * 2 ** 32;
    const ab = Math.floor(v / sizeC);
    this.c = v - ab * sizeC;
    this.a = Math.floor(ab / sizeB);
    this.b = ab - this.a * sizeB;
  }

  /** Numbers over 53 bits: divided by hand, 24 bits (the most a size has) at a time. */
  private readThreeLarge(low: number, count: number, sizeB: number, sizeC: number) {
    const middle = this.readLowFirst(Math.min(count, 32));
    const high = count > 32 ? this.readLowFirst(count - 32) : 0;
    const digits = [high * 2 ** 16 + (middle >>> 16), (middle & 0xffff) * 2 ** 8 + (low >>> 24), low & 0xffffff];
    const divide = (size: number) => {
      let rest = 0;
      for (let i = 0; i < 3; i++) {
        const v = rest * 2 ** 24 + digits[i];
        digits[i] = Math.floor(v / size);
        rest = v - digits[i] * size;
      }
      return rest;
    };
    this.c = divide(sizeC);
    this.b = divide(sizeB);
    this.a = digits[1] * 2 ** 24 + digits[2];
  }
}

/** The bits a number up to `size` is written in: all 32 from 2^30 on, where the count in the format's code overflows */
const bitsOf = (size: number) => (size >= 2 ** 30 ? 32 : 32 - Math.clz32(size));

/** The bits of a product of sizes up to 24 bits each */
const bitsOfProduct = (sizes: number[]) =>
  sizes.reduce((product, size) => product * BigInt(size), 1n).toString(2).length;

interface FrameInfo {
  natoms: number;
  /** Bytes, from the start of the data: the coordinates, and the next frame */
  body: number;
  bodySize: number;
  end: number;
}

/**
 * Reads the header at `offset` and checks it, before anything is allocated or decoded. Undefined when the data ends
 * inside the frame; throws when what is there cannot be a frame.
 */
function readFrameInfo(dv: DataView, offset: number): FrameInfo | undefined {
  const available = dv.byteLength - offset;

  if (available < 4) return;
  const magic = dv.getInt32(offset);
  // 2023, for frames of any size (GROMACS writes it above 298,261,617 atoms): the size of the coordinates has 64 bits, not 32
  if (magic !== 1995 && magic !== 2023) throw new Error(`its magic number is ${magic}, not 1995 or 2023`);

  if (available < PlainHeaderSize) return;
  const natoms = dv.getInt32(offset + 4);
  const count = dv.getInt32(offset + 52);
  if (natoms < 0) throw new Error(`its atom count is ${natoms}`);
  if (count !== natoms) throw new Error(`its atom count is ${natoms}, then ${count}`);

  let headerSize = PlainHeaderSize;
  let bodySize = natoms * 12;
  if (natoms > MaxPlainAtoms) {
    headerSize += magic === 2023 ? 40 : 36;
    if (available < headerSize) return;

    const precision = dv.getFloat32(offset + 56);
    if (!(precision > 0 && precision < Infinity)) throw new Error(`its precision is ${precision}`);
    for (let i = 0; i < 3; i++) {
      const range = dv.getInt32(offset + 72 + i * 4) - dv.getInt32(offset + 60 + i * 4) + 1;
      if (range < 1 || range > 0x7fffffff) throw new Error(`the range of its coordinates is ${range}`);
    }
    const smallidx = dv.getInt32(offset + 84);
    if (smallidx < FirstIdx || smallidx > LastIdx) throw new Error(`the index of its small sizes is ${smallidx}`);

    // read unsigned: a negative size is one too large
    bodySize = dv.getUint32(offset + headerSize - 4);
    if (magic === 2023) bodySize += dv.getUint32(offset + headerSize - 8) * 2 ** 32;
    // an atom takes from 2 bits to three 32-bit numbers and 6 bits
    if (bodySize < natoms / 4 || bodySize > natoms * 13) {
      throw new Error(`the size of its coordinates is ${bodySize} bytes for ${natoms} atoms`);
    }
  }

  const body = offset + headerSize;
  const end = body + Math.ceil(bodySize / 4) * 4;
  return end > dv.byteLength ? undefined : { natoms, body, bodySize, end };
}

type FrameCoords = XtcFile['frames'][0];

function readPlain(dv: DataView, body: number, coords: FrameCoords) {
  for (let i = 0; i < coords.count; ++i) {
    coords.x[i] = dv.getFloat32(body + i * 12) * 10;
    coords.y[i] = dv.getFloat32(body + i * 12 + 4) * 10;
    coords.z[i] = dv.getFloat32(body + i * 12 + 8) * 10;
  }
}

/**
 * Decodes the frame whose header is at `offset`. `packed`: its compressed bytes, then `Padding` zeros, so a frame that
 * says more than it has reads those and not the next frame.
 *
 * Coordinates are whole steps from the frame's minimum. An atom written whole is followed by a run of up to ten written
 * as small steps from the atom before; the size of a small step moves along `MagicInts` from run to run.
 */
function readCompressed(dv: DataView, offset: number, packed: Uint8Array, coords: FrameCoords) {
  const { count, x, y, z } = coords;
  const toNm = 1.0 / dv.getFloat32(offset + 56);
  const [minX, minY, minZ] = [60, 64, 68].map((at) => dv.getInt32(offset + at));
  const sizes = [72, 76, 80].map((at) => dv.getInt32(offset + at) - dv.getInt32(offset + at - 12) + 1);
  const [sizeX, sizeY, sizeZ] = sizes;
  // sizes over 24 bits are not multiplied into one number
  const isSeparate = sizes.some((s) => s > 0xffffff);
  const wholeBits = isSeparate ? 0 : bitsOfProduct(sizes);

  const bits = new BitReader(packed);
  let smallidx = dv.getInt32(offset + 84);
  let run = 0;
  let i = 0;

  // in nm in single precision first, then Å: as GROMACS gives them
  const put = (px: number, py: number, pz: number) => {
    x[i] = Math.fround(px * toNm) * 10;
    y[i] = Math.fround(py * toNm) * 10;
    z[i] = Math.fround(pz * toNm) * 10;
    i++;
  };

  while (i < count) {
    let px = minX;
    let py = minY;
    let pz = minZ;
    if (isSeparate) {
      px += bits.read(bitsOf(sizeX));
      py += bits.read(bitsOf(sizeY));
      pz += bits.read(bitsOf(sizeZ));
    } else {
      bits.readThree(wholeBits, sizeY, sizeZ);
      px += bits.a;
      py += bits.b;
      pz += bits.c;
    }

    // whether the run's length or the small size changes: 3 * length + (0: smaller, 1: the same, 2: larger)
    let change = 0;
    if (bits.read(1) === 1) {
      const v = bits.read(5);
      change = (v % 3) - 1;
      run = Math.floor(v / 3);
    }
    if (i + 1 + run > count) throw new Error('its coordinates are of more atoms than its count');

    if (run === 0) put(px, py, pz);
    const size = MagicInts[smallidx];
    const half = size >> 1;
    for (let k = 0; k < run; k++) {
      bits.readThree(smallidx, size, size);
      const qx = px + bits.a - half;
      const qy = py + bits.b - half;
      const qz = pz + bits.c - half;
      put(qx, qy, qz);
      // the whole atom comes second, for waters: written as hydrogen, oxygen, hydrogen
      if (k === 0) put(px, py, pz);
      px = qx;
      py = qy;
      pz = qz;
    }

    smallidx += change;
    if (smallidx < FirstIdx || smallidx > LastIdx) throw new Error(`the index of its small sizes is ${smallidx}`);
    if (bits.isPastEnd) throw new Error('its coordinates are longer than their size');
  }
}

async function parseInternal(ctx: RuntimeContext, data: Uint8Array) {
  // https://github.com/gromacs/gromacs/blob/master/src/gromacs/fileio/xtcio.cpp
  // https://github.com/gromacs/gromacs/blob/master/src/gromacs/fileio/libxdrf.cpp

  const dv = new DataView(data.buffer, data.byteOffset, data.byteLength);

  const f: XtcFile = {
    frames: [],
    boxes: [],
    times: [],
    timeOffset: 0,
    deltaTime: 0,
  };
  const { frames, boxes, times } = f;
  const warnings: string[] = [];

  let offset = 0;

  do {
    const start = offset;
    try {
      const info = readFrameInfo(dv, start);
      if (!info) {
        if (frames.length === 0) throw new Error('the file ends inside it');
        warnings.push(`The file ends inside frame ${frames.length + 1}, which is left out.`);
        break;
      }

      const { natoms, body, bodySize, end } = info;
      const coords: FrameCoords = {
        count: natoms,
        x: new Float32Array(natoms),
        y: new Float32Array(natoms),
        z: new Float32Array(natoms),
      };
      if (natoms <= MaxPlainAtoms) readPlain(dv, body, coords);
      else {
        const packed = new Uint8Array(bodySize + Padding);
        packed.set(data.subarray(body, body + bodySize));
        readCompressed(dv, start, packed, coords);
      }
      offset = end;

      const box = new Float32Array(9);
      for (let i = 0; i < 9; ++i) box[i] = dv.getFloat32(start + 16 + i * 4) * 10;

      frames.push(coords);
      boxes.push(box as unknown as number[]);
      times.push(dv.getFloat32(start + 12));
    } catch (e) {
      throw new Error(`Cannot read XTC frame ${frames.length + 1} (at byte ${start}): ${e.message}`);
    }

    if (ctx.shouldUpdate) {
      await ctx.update({ current: offset, max: data.length });
    }
  } while (offset < data.length);

  if (times.length >= 1) {
    f.timeOffset = times[0];
  }
  if (times.length >= 2) {
    f.deltaTime = times[1] - times[0];
  }

  return { file: f, warnings };
}

export function parseXtc(data: Uint8Array) {
  return Task.create<Result<XtcFile>>('Parse XTC', async (ctx) => {
    try {
      ctx.update({ canAbort: true, message: 'Parsing trajectory...' });
      const { file, warnings } = await parseInternal(ctx, data);
      return Result.success(file, warnings);
    } catch (e) {
      return Result.error('' + e);
    }
  });
}
