/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An encoder of XTC, for files made in the test. The format is what GROMACS's `xdr3dfcoord` (`libxdrf.cpp`) writes.
// Not for ranges of 2^30 steps and more, which that code does not read back either.

/** The sizes small differences are coded with; the format's table, three steps to a doubling. */
const MagicInts = [
  0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 101, 128, 161, 203, 256, 322, 406, 512, 645,
  812, 1024, 1290, 1625, 2048, 2580, 3250, 4096, 5060, 6501, 8192, 10321, 13003, 16384, 20642, 26007, 32768, 41285,
  52015, 65536, 82570, 104031, 131072, 165140, 208063, 262144, 330280, 416127, 524287, 660561, 832255, 1048576, 1321122,
  1664510, 2097152, 2642245, 3329021, 4194304, 5284491, 6658042, 8388607, 10568983, 13316085, 16777216,
];
const FirstIndex = 9;
const LastIndex = MagicInts.length - 1;
/** Atoms coded as differences from the one before, at most, after a whole one */
const MaxRun = 8;

export interface XtcFrameOptions {
  /** nm, 3 values an atom */
  xyz: ArrayLike<number>;
  /** Steps to a nm */
  precision?: number;
  /** ps */
  time?: number;
  /** 1995: a 32-bit size of the compressed bytes; 2023: a 64-bit one */
  magic?: 1995 | 2023;
}

/** Where a frame's fields are, in bytes from its start. */
export const XtcOffset = { magic: 0, atoms: 4, count: 52, precision: 56, min: 60, max: 72, smallIndex: 84, size: 88 };

class BitWriter {
  private bytes = new Uint8Array(1024);
  private bits = 0;

  /** The low `count` bits of `value`, the highest first. */
  write(count: number, value: number) {
    for (let i = count - 1; i >= 0; i--) {
      const at = this.bits >> 3;
      if (at === this.bytes.length) {
        const grown = new Uint8Array(at * 2);
        grown.set(this.bytes);
        this.bytes = grown;
      }
      if (Math.floor(value / 2 ** i) % 2) this.bytes[at] |= 0x80 >> (this.bits & 7);
      this.bits++;
    }
  }

  /** Three numbers below their sizes as one number of `count` bits, its lowest byte first. */
  writeThree(count: number, sizes: number[], [a, b, c]: number[]) {
    let value = (BigInt(a) * BigInt(sizes[1]) + BigInt(b)) * BigInt(sizes[2]) + BigInt(c);
    for (; count > 8; count -= 8) {
      this.write(8, Number(value & 0xffn));
      value >>= 8n;
    }
    this.write(count, Number(value));
  }

  done() {
    return this.bytes.slice(0, Math.ceil(this.bits / 8));
  }
}

const bitLength = (value: bigint) => value.toString(2).length;

/** The nearest step, halves away from zero, in single precision as the format's writer has it. */
function toSteps(xyz: ArrayLike<number>, precision: number) {
  return Array.from(xyz, (v) => {
    const scaled = Math.fround(Math.fround(v) * Math.fround(precision));
    return Math.trunc(Math.fround(v >= 0 ? scaled + 0.5 : scaled - 0.5)) + 0;
  });
}

function compress(steps: number[]) {
  const count = steps.length / 3;
  const atom = (i: number) => steps.slice(i * 3, i * 3 + 3);
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  let least = Infinity;
  for (let i = 0; i < count; i++) {
    let apart = 0;
    for (let k = 0; k < 3; k++) {
      const v = steps[i * 3 + k];
      min[k] = Math.min(min[k], v);
      max[k] = Math.max(max[k], v);
      if (i > 0) apart += Math.abs(v - steps[i * 3 - 3 + k]);
    }
    if (i > 0) least = Math.min(least, apart);
  }

  const sizes = min.map((v, k) => max[k] - v + 1);
  const isLarge = sizes.some((s) => s > 0xffffff);
  const wholeBits = bitLength(sizes.reduce((p, s) => p * BigInt(s), 1n));

  let index = FirstIndex;
  while (index < LastIndex && MagicInts[index] < least) index++;
  const smallIndex = index;
  const maxIndex = Math.min(LastIndex, index + 8);
  const minIndex = maxIndex - 8;
  const larger = MagicInts[maxIndex] >> 1;

  const out = new BitWriter();
  let prevRun = -1;
  let prev = [0, 0, 0];
  const isWithin = (a: number[], b: number[], d: number) => a.every((v, k) => Math.abs(v - b[k]) < d);

  let i = 0;
  while (i < count) {
    const small = MagicInts[index] >> 1;
    const smaller = MagicInts[Math.max(FirstIndex, index - 1)] >> 1;
    let current = atom(i);
    let step = 0;
    if (index < maxIndex && i > 0 && isWithin(current, prev, larger)) step = 1;
    else if (index > minIndex) step = -1;

    const hasRun = i + 1 < count && isWithin(current, atom(i + 1), small);
    if (hasRun) {
      // a water's hydrogen goes before its oxygen: both hydrogens are then near the atom before
      const next = atom(i + 1);
      for (let k = 0; k < 3; k++) {
        steps[i * 3 + k] = next[k];
        steps[i * 3 + 3 + k] = current[k];
      }
      current = next;
    } else if (step < 0) {
      step = 0;
    }

    const whole = current.map((v, k) => v - min[k]);
    if (isLarge) whole.forEach((v, k) => out.write(bitLength(BigInt(sizes[k])), v));
    else out.writeThree(wholeBits, sizes, whole);
    prev = current;
    i++;

    const run: number[][] = [];
    while (hasRun && run.length < MaxRun && i < count) {
      current = atom(i);
      if (!isWithin(current, prev, small)) break;
      const d = current.map((v, k) => v - prev[k]);
      if (step < 0 && d[0] ** 2 + d[1] ** 2 + d[2] ** 2 >= smaller ** 2) step = 0;
      run.push(d.map((v) => v + small));
      prev = current;
      i++;
    }

    if (run.length !== prevRun || step !== 0) {
      prevRun = run.length;
      out.write(1, 1);
      out.write(5, run.length * 3 + step + 1);
    } else {
      out.write(1, 0);
    }
    const size = MagicInts[index];
    for (const d of run) out.writeThree(index, [size, size, size], d);
    index += step;
  }
  return { min, max, smallIndex, bytes: out.done() };
}

/** One frame, in a box of 1 nm. */
export function xtcFrame({ xyz, precision = 1000, time = 0, magic = 1995 }: XtcFrameOptions): Uint8Array {
  const count = xyz.length / 3;
  const packed = count > 9 ? compress(toSteps(xyz, precision)) : undefined;
  const sizeBytes = magic === 2023 ? 8 : 4;
  const length = packed ? XtcOffset.size + sizeBytes + Math.ceil(packed.bytes.length / 4) * 4 : 56 + count * 12;
  const bytes = new Uint8Array(length);
  const dv = new DataView(bytes.buffer);
  dv.setInt32(XtcOffset.magic, magic);
  dv.setInt32(XtcOffset.atoms, count);
  dv.setFloat32(12, time);
  for (const i of [0, 4, 8]) dv.setFloat32(16 + i * 4, 1);
  dv.setInt32(XtcOffset.count, count);
  if (!packed) {
    for (let i = 0; i < count * 3; i++) dv.setFloat32(56 + i * 4, xyz[i]);
    return bytes;
  }
  dv.setFloat32(XtcOffset.precision, precision);
  packed.min.forEach((v, k) => dv.setInt32(XtcOffset.min + k * 4, v));
  packed.max.forEach((v, k) => dv.setInt32(XtcOffset.max + k * 4, v));
  dv.setInt32(XtcOffset.smallIndex, packed.smallIndex);
  // the high half of a 64-bit size stays 0
  dv.setInt32(XtcOffset.size + sizeBytes - 4, packed.bytes.length);
  bytes.set(packed.bytes, XtcOffset.size + sizeBytes);
  return bytes;
}

export function concat(parts: Uint8Array[]): Uint8Array {
  const all = new Uint8Array(parts.reduce((n, p) => n + p.length, 0));
  let at = 0;
  for (const p of parts) {
    all.set(p, at);
    at += p.length;
  }
  return all;
}

/** Numbers in [0, 1) that are the same every run. */
export function random(seed: number) {
  return () => {
    seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0;
    return seed / 2 ** 32;
  };
}

/** Coordinates (nm) whose compression takes the format's different paths. */
export const XtcShapes = {
  /** Three-atom molecules on a jittered grid: the runs of two the format is made for */
  water(count: number, next = random(1)) {
    const side = Math.ceil(Math.cbrt(count / 3));
    const xyz = new Float32Array(count * 3);
    let o = [0, 0, 0];
    for (let i = 0; i < count; i++) {
      const m = Math.floor(i / 3);
      const cell = [m % side, Math.floor(m / side) % side, Math.floor(m / side / side)];
      if (i % 3 === 0) o = cell.map((c) => c * 0.31 + next() * 0.1);
      for (let k = 0; k < 3; k++) xyz[i * 3 + k] = o[k] + (i % 3 === 0 ? 0 : next() * 0.11 - 0.055);
    }
    return xyz;
  },
  /** A chain of short steps with a jump now and then: long runs, their size moving up and down */
  chain(count: number, next = random(2), step = 0.15) {
    const xyz = new Float32Array(count * 3);
    const at = [0, 0, 0];
    for (let i = 0; i < count; i++) {
      const reach = next() < 0.03 ? 4 : step * (1 + Math.sin(i / 40));
      for (let k = 0; k < 3; k++) {
        at[k] += (next() - 0.5) * reach;
        xyz[i * 3 + k] = at[k];
      }
    }
    return xyz;
  },
  /** Atoms anywhere in a cube of `size`: none near the one before */
  scattered(count: number, next = random(3), size = 10) {
    return Float32Array.from({ length: count * 3 }, () => (next() - 0.5) * size);
  },
};
