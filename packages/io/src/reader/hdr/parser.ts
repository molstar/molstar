/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Task, type RuntimeContext } from '@molstar/core/task';
import type { ReadonlyUint8Array } from '@molstar/core/util/type-helpers';
import { ReaderResult as Result } from '../result.js';
import type { HdrFile } from './schema.js';

/** Whether `data` starts as a Radiance picture does (`#?RADIANCE`, `#?RGBE`) */
export function isHdr(data: ReadonlyUint8Array) {
  return data.length > 2 && data[0] === 0x23 && data[1] === 0x3f;
}

/** Bytes a header is looked for in; more is another file */
const MaxHeaderSize = 1 << 16;
/** Pixels of a line that are run-length encoded: four runs, each a component of the whole line */
const MinRunWidth = 8;
const MaxRunWidth = 0x7fff;
/** Lines read before the task may report, and others get their turn */
const LinesPerUpdate = 32;

interface Header {
  readonly exposure: number;
  /** the axis lines follow each other along, and that of a line's pixels */
  readonly lines: Axis;
  readonly pixels: Axis;
  /** where the pixels start */
  readonly end: number;
}
interface Axis {
  readonly name: 'X' | 'Y';
  /** `+X` to the right, `+Y` up */
  readonly sign: 1 | -1;
  readonly count: number;
}

function parseHeader(data: ReadonlyUint8Array): Header | string {
  let at = 0;
  let line = 0;
  const nextLine = () => {
    const limit = Math.min(data.length, MaxHeaderSize);
    let end = at;
    while (end < limit && data[end] !== 0x0a) ++end;
    if (end >= limit) return undefined;
    let text = '';
    for (let i = at; i < end; ++i) text += String.fromCharCode(data[i]);
    at = end + 1;
    line += 1;
    return text.trimEnd();
  };

  if (!isHdr(data)) return 'not a Radiance picture';
  nextLine();
  let exposure = 1;
  for (;;) {
    const text = nextLine();
    if (text === undefined) return 'the header does not end';
    if (!text) break;
    const [name, value = ''] = text.split('=', 2).map((v) => v.trim());
    if (name === 'FORMAT' && value !== '32-bit_rle_rgbe') return `the format '${value}' is not read`;
    if (name === 'EXPOSURE') {
      const v = parseFloat(value);
      if (!(v > 0 && v < Infinity)) return `not an exposure: '${value}'`;
      exposure *= v;
    }
  }
  const size = nextLine();
  const m = size && /^([+-])([XY]) +(\d+) +([+-])([XY]) +(\d+)$/.exec(size);
  if (!m || m[2] === m[5]) return `no size in line ${line}`;
  const axis = (i: number): Axis => ({
    name: m[i + 1] as 'X' | 'Y',
    sign: m[i] === '+' ? 1 : -1,
    count: parseInt(m[i + 2], 10),
  });
  const [lines, pixels] = [axis(1), axis(4)];
  if (!lines.count || !pixels.count) return 'it has no pixels';
  return { exposure, lines, pixels, end: at };
}

/** Reads one line of `width` pixels at `at` into `line`; where the next one starts, or what is wrong */
function readLine(line: Uint8Array, data: ReadonlyUint8Array, at: number, width: number): number | string {
  const isEncoded =
    width >= MinRunWidth && width <= MaxRunWidth && data[at] === 2 && data[at + 1] === 2 && data[at + 2] < 0x80;
  if (!isEncoded) {
    if (at + width * 4 > data.length) return 'ends early';
    // a pixel of 1, 1, 1 repeats the one before it, in the oldest files
    for (let i = at, il = at + width * 4; i < il; i += 4) {
      if (data[i] === 1 && data[i + 1] === 1 && data[i + 2] === 1) return 'has the old encoding, which is not read';
    }
    line.set(data.subarray(at, at + width * 4));
    return at + width * 4;
  }
  if (((data[at + 2] << 8) | data[at + 3]) !== width) return 'has another width';
  at += 4;
  for (let c = 0; c < 4; ++c) {
    for (let x = 0; x < width; ) {
      const code = data[at++];
      // (past the end: undefined, no count)
      const count = code > 128 ? code - 128 : code;
      if (!(count > 0) || x + count > width) return at > data.length ? 'ends early' : 'has a run past its end';
      if (code > 128) {
        const value = data[at++];
        for (const end = x + count; x < end; ++x) line[x * 4 + c] = value;
      } else {
        for (const end = x + count; x < end; ++x) line[x * 4 + c] = data[at++];
      }
      if (at > data.length) return 'ends early';
    }
  }
  return at;
}

async function parseInternal(ctx: RuntimeContext, data: ReadonlyUint8Array, maxSize: number): Promise<Result<HdrFile>> {
  const header = parseHeader(data);
  if (typeof header === 'string') return Result.error(header);
  const { lines, pixels, exposure } = header;
  if (lines.count > maxSize || pixels.count > maxSize) {
    return Result.error(`it is ${pixels.count} × ${lines.count} pixels, more than ${maxSize} a side`);
  }
  // what the smallest line of this many pixels takes, before memory is asked for: the size is anyone's word
  const smallest =
    pixels.count >= MinRunWidth && pixels.count <= MaxRunWidth
      ? 4 + 8 * Math.ceil(pixels.count / 127)
      : 4 * pixels.count;
  if (lines.count * smallest > data.length - header.end) return Result.error('it ends before its last line');

  const [width, height] = lines.name === 'Y' ? [pixels.count, lines.count] : [lines.count, pixels.count];
  const rgbe = new Uint8Array(width * height * 4);
  // where a pixel goes, from the first on: the picture may be stored turned or mirrored
  const step = ({ name, sign }: Axis) => (name === 'X' ? sign : -sign * width);
  const [lineStep, pixelStep] = [step(lines), step(pixels)];
  const start = Math.max(-lineStep, 0) * (lines.count - 1) + Math.max(-pixelStep, 0) * (pixels.count - 1);

  const line = new Uint8Array(pixels.count * 4);
  let at = header.end;
  for (let l = 0; l < lines.count; ++l) {
    const next = readLine(line, data, at, pixels.count);
    if (typeof next === 'string') return Result.error(`line ${l + 1} of its pixels ${next}`);
    at = next;
    let o = (start + l * lineStep) * 4;
    if (pixelStep === 1) {
      rgbe.set(line, o);
    } else {
      for (let i = 0; i < line.length; i += 4, o += pixelStep * 4) {
        for (let c = 0; c < 4; ++c) rgbe[o + c] = line[i + c];
      }
    }
    if (l % LinesPerUpdate === LinesPerUpdate - 1 && ctx.shouldUpdate) {
      await ctx.update({ message: 'Reading pixels...', current: l + 1, max: lines.count });
    }
  }
  return Result.success({ width, height, rgbe, exposure });
}

/** Parses a Radiance picture (`.hdr`), run-length encoded or not, of at most `maxSize` pixels a side */
export function parseHdr(data: ReadonlyUint8Array, maxSize = Infinity) {
  return Task.create<Result<HdrFile>>('Parse HDR', (ctx) => parseInternal(ctx, data, maxSize));
}
