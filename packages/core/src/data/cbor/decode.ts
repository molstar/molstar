/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// CBOR's decoder (RFC 8949), a reader of untrusted bytes: every major type, definite and indefinite lengths; half,
// single and double floats as numbers; an integer past ±2^53 and a bignum (tags 2, 3) as a bigint; the self-describe
// tag (55799) dropped wherever it stands, nested too, with no depth level (it pads an aligned column); any other tag given to a hook (`cborColumnDecoder` for typed arrays), else a `CborTag`. It never
// writes its input, bounds its depth, and fails only with a `CborError`, which carries the offset and a kind the
// caller turns into its issues.

import { MAX_STRING_LENGTH } from '../../util/string-like.js';
import { utf8ReadValue } from '../../util/utf8.js';
import { CborSelfDescribeTag, CborSimple, CborTag } from './encode.js';

/** What went wrong: bytes that are no CBOR (`syntax`), too deep, a tag refused, a map's keys. */
export type CborErrorKind = 'syntax' | 'depth' | 'tag' | 'duplicate_key' | 'key_type';

/** The decoder's one error: a kind and the offset of the item at fault. */
export class CborError extends Error {
  constructor(
    readonly kind: CborErrorKind,
    readonly offset: number,
    readonly reason: string,
  ) {
    super(`${reason} (CBOR, byte ${offset})`);
    this.name = 'CborError';
  }
}

/**
 * Decode a tag's content. A byte string content is a view into the input (copy what is kept). Returning undefined
 * gives a `CborTag` (its byte string copied); throwing refuses the tag, a `CborError` of kind `tag` at its offset.
 */
export type CborTagDecoder = (tag: number, content: unknown) => unknown;

/** Arrays, maps and tags nested deeper than this are a `depth` error: the parser recurses. */
export const CborMaxDepth = 1024;

export interface CborDecodeOptions {
  /** The hook for tags other than 2, 3 and 55799. */
  readonly tags?: CborTagDecoder;
  /** At most this many arrays, maps and tags nested (`CborMaxDepth`). */
  readonly maxDepth?: number;
  /** An integer map key is read as its decimal text (default); `false` refuses it, `key_type`. */
  readonly integerKeys?: boolean;
}

interface CborState {
  readonly buffer: Uint8Array;
  readonly view: DataView;
  offset: number;
  depth: number;
  readonly maxDepth: number;
  readonly integerKeys: boolean;
  readonly tags?: CborTagDecoder;
  /** An 8-byte argument past 2^53, when `argument` returned -1. */
  big: bigint;
}

function createCborState(buffer: Uint8Array, options?: CborDecodeOptions): CborState {
  return {
    buffer,
    view: new DataView(buffer.buffer, buffer.byteOffset, buffer.byteLength),
    offset: 0,
    depth: 0,
    maxDepth: options?.maxDepth ?? CborMaxDepth,
    integerKeys: options?.integerKeys ?? true,
    tags: options?.tags,
    big: 0n,
  };
}

/** The one CBOR item that `buffer` holds; bytes after it are a `syntax` error. Fails only with a `CborError`. */
export function decodeCbor(buffer: Uint8Array, options?: CborDecodeOptions): unknown {
  const state = createCborState(buffer, options);
  let value: unknown;
  try {
    value = parse(state);
  } catch (e) {
    // a `maxDepth` past what the stack holds: the overflow is the depth error it stands for
    if (isStackOverflow(e)) throw new CborError('depth', state.offset, 'Nested deeper than the stack holds');
    // another engine limit (a bignum, a string, an array too large) the item's own guard did not place
    if (e instanceof RangeError) throw new CborError('syntax', state.offset, `Past an engine limit: ${e.message}`);
    throw e;
  }
  if (state.offset !== buffer.length) fail('syntax', state.offset, 'Bytes after the item');
  return value;
}

/**
 * A copy of `bytes` whose buffer is exactly them. `set`, never `slice`: a Node `Buffer`'s `slice` is a view into the
 * input, and `subarray` and `slice` of a `Buffer` make `Buffer`s.
 */
export function copyBytes(bytes: Uint8Array): Uint8Array {
  const out = new Uint8Array(bytes.length);
  out.set(bytes);
  return out;
}

/** The engine's stack overflow (V8, JavaScriptCore: "call stack"; SpiderMonkey: "too much recursion"). */
function isStackOverflow(e: unknown): boolean {
  return e instanceof RangeError && /call stack|too much recursion/i.test(e.message);
}

const Break = 0xff;
const Indefinite = -2;
const MaxSafeHi = 0x200000; // 2^53 / 2^32

function fail(kind: CborErrorKind, offset: number, reason: string): never {
  throw new CborError(kind, offset, reason);
}

function need(s: CborState, at: number, n: number) {
  if (at + n > s.buffer.length) fail('syntax', at, `Truncated: ${n} byte(s) needed, ${s.buffer.length - at} left`);
}

/**
 * The argument of the head at `s.offset` (major type and additional info `ai`), advancing past the head: a number;
 * `Indefinite` for additional info 31; -1 for an 8-byte argument past 2^53, its value in `s.big`.
 */
function argument(s: CborState, ai: number): number {
  const at = s.offset;
  if (ai < 24) {
    s.offset = at + 1;
    return ai;
  }
  switch (ai) {
    case 24:
      need(s, at, 2);
      s.offset = at + 2;
      return s.buffer[at + 1];
    case 25:
      need(s, at, 3);
      s.offset = at + 3;
      return s.view.getUint16(at + 1);
    case 26:
      need(s, at, 5);
      s.offset = at + 5;
      return s.view.getUint32(at + 1);
    case 27: {
      need(s, at, 9);
      s.offset = at + 9;
      const hi = s.view.getUint32(at + 1);
      const lo = s.view.getUint32(at + 5);
      if (hi < MaxSafeHi) return hi * 0x100000000 + lo;
      s.big = (BigInt(hi) << 32n) | BigInt(lo);
      return -1;
    }
    case 31:
      s.offset = at + 1;
      return Indefinite;
  }
  return fail('syntax', at, `Reserved additional information ${ai}`);
}

/** A length: definite and within what the bytes left can hold, `items` items of at least `bytes` each. */
function length(s: CborState, at: number, n: number, bytes: number) {
  if (n < 0 || n * bytes > s.buffer.length - s.offset)
    fail('syntax', at, `Truncated: a length of ${n < 0 ? s.big : n} with ${s.buffer.length - s.offset} byte(s) left`);
  return n;
}

function enter(s: CborState, at: number) {
  if (++s.depth > s.maxDepth) fail('depth', at, `Nested deeper than ${s.maxDepth} levels`);
}

const strictUtf8 = new TextDecoder('utf-8', { fatal: true, ignoreBOM: true });

/** Strict UTF-8, a leading U+FEFF kept (a value, not a byte order mark). */
function text(s: CborState, at: number, start: number, n: number): string {
  const b = s.buffer;
  if (n <= 24) {
    let ascii = true;
    for (let i = start, e = start + n; i < e; i++)
      if (b[i] >= 0x80) {
        ascii = false;
        break;
      }
    if (ascii) return utf8ReadValue(b, start, n);
  }
  try {
    return strictUtf8.decode(b.subarray(start, start + n));
  } catch {
    return fail('syntax', at, 'A text string that is not UTF-8');
  }
}

/** A definite string chunk's head at `s.offset`, of `major`; returns its payload's length, the offset past the head. */
function chunk(s: CborState, major: number): number {
  const at = s.offset;
  need(s, at, 1);
  const b = s.buffer[at];
  if (b >> 5 !== major || (b & 31) === 31) fail('syntax', at, 'An indefinite string holds a chunk of another type');
  return length(s, at, argument(s, b & 31), 1);
}

function byteString(s: CborState, at: number, n: number, view: boolean): Uint8Array {
  if (n !== Indefinite) {
    length(s, at, n, 1);
    const o = s.offset;
    s.offset = o + n;
    const bytes = s.buffer.subarray(o, o + n);
    return view ? bytes : copyBytes(bytes);
  }
  const parts: Uint8Array[] = [];
  let total = 0;
  while (true) {
    need(s, s.offset, 1);
    if (s.buffer[s.offset] === Break) break;
    const m = chunk(s, 2);
    // an empty chunk adds nothing: no view for it (a run of them would allocate one each)
    if (m === 0) continue;
    parts.push(s.buffer.subarray(s.offset, s.offset + m));
    s.offset += m;
    total += m;
  }
  s.offset++;
  const out = new Uint8Array(total);
  let o = 0;
  for (const p of parts) {
    out.set(p, o);
    o += p.length;
  }
  return out;
}

function textString(s: CborState, at: number, n: number): string {
  if (n !== Indefinite) {
    length(s, at, n, 1);
    const o = s.offset;
    s.offset = o + n;
    return text(s, at, o, n);
  }
  let out = '';
  while (true) {
    need(s, s.offset, 1);
    if (s.buffer[s.offset] === Break) break;
    const head = s.offset;
    const m = chunk(s, 3);
    // each chunk is UTF-8 on its own (RFC 8949 §3.2.3): a code point never spans two
    const part = text(s, head, s.offset, m);
    // a longer one would throw a RangeError while joined
    if (out.length + part.length > MAX_STRING_LENGTH)
      fail('syntax', at, "A text string past the engine's length limit");
    out += part;
    s.offset += m;
  }
  s.offset++;
  return out;
}

/** Whether the next byte is a break, consuming it. */
function isBreak(s: CborState): boolean {
  need(s, s.offset, 1);
  if (s.buffer[s.offset] !== Break) return false;
  s.offset++;
  return true;
}

function array(s: CborState, at: number, n: number): unknown[] {
  enter(s, at);
  // grown as items are read, never sized by the header: nested headers may each claim every byte left
  const out: unknown[] = [];
  if (n === Indefinite) {
    while (!isBreak(s)) out.push(parse(s));
  } else {
    length(s, at, n, 1);
    for (let i = 0; i < n; i++) out.push(parse(s));
  }
  s.depth--;
  return out;
}

function key(s: CborState): string {
  const at = s.offset;
  need(s, at, 1);
  // by its head, before it is read: a key of another type never reaches a tag hook or allocates
  const major = s.buffer[at] >> 5;
  if (major === 3) return parse(s) as string;
  if (s.integerKeys && (major === 0 || major === 1)) return String(parse(s));
  // a simple value or float is read first, so a break or a reserved head there stays a syntax error
  if (major === 7) parse(s);
  return fail('key_type', at, 'A map key that is not a text string');
}

function entry(s: CborState, out: Record<string, unknown>) {
  const at = s.offset;
  const k = key(s);
  if (Object.hasOwn(out, k)) fail('duplicate_key', at, `The map key ${JSON.stringify(k)} given twice`);
  // `__proto__` is an own key, as JSON.parse makes it, never the object's prototype
  if (k === '__proto__')
    Object.defineProperty(out, k, { value: parse(s), enumerable: true, writable: true, configurable: true });
  else out[k] = parse(s);
}

function map(s: CborState, at: number, n: number): Record<string, unknown> {
  enter(s, at);
  const out: Record<string, unknown> = {};
  if (n === Indefinite) {
    while (!isBreak(s)) entry(s, out);
  } else {
    length(s, at, n, 2);
    for (let i = 0; i < n; i++) entry(s, out);
  }
  s.depth--;
  return out;
}

const HexByte = Array.from({ length: 256 }, (_, i) => i.toString(16).padStart(2, '0'));

function bignum(s: CborState, at: number, negative: boolean): bigint {
  need(s, s.offset, 1);
  const b = s.buffer[s.offset];
  if (b >> 5 !== 2) fail('tag', at, `A bignum (tag ${negative ? 3 : 2}) over no byte string`);
  const bytes = byteString(s, s.offset, argument(s, b & 31), true);
  // by its hex digits, in linear time (bytewise shifts are quadratic)
  const digits: string[] = new Array(bytes.length);
  for (let i = 0; i < bytes.length; i++) digits[i] = HexByte[bytes[i]];
  let n = 0n;
  try {
    if (bytes.length) n = BigInt(`0x${digits.join('')}`);
  } catch (e) {
    // past the engine's bigint size
    if (e instanceof RangeError) fail('syntax', at, `A bignum past the engine's limit: ${e.message}`);
    throw e;
  }
  return negative ? -1n - n : n;
}

function tag(s: CborState, at: number, t: number): unknown {
  if (t === Indefinite) fail('syntax', at, 'A tag of indefinite length');
  if (t < 0) fail('tag', at, `A tag number past 2^53 (${s.big})`);
  enter(s, at);
  let value: unknown;
  if (t === 2 || t === 3) value = bignum(s, at, t === 3);
  else {
    // a definite byte string content is a view for the hook, copied if no hook keeps it
    need(s, s.offset, 1);
    const b = s.buffer[s.offset];
    const isView = b >> 5 === 2 && (b & 31) !== 31;
    const content = isView ? byteString(s, s.offset, argument(s, b & 31), true) : parse(s);
    if (s.tags) {
      try {
        value = s.tags(t, content);
      } catch (e) {
        if (e instanceof CborError) throw e;
        if (isStackOverflow(e)) fail('depth', at, `Tag ${t}'s hook overflowed the stack`);
        fail('tag', at, `Tag ${t} refused: ${e instanceof Error ? e.message : String(e)}`);
      }
    }
    if (value === undefined) value = new CborTag(t, isView ? copyBytes(content as Uint8Array) : content);
  }
  s.depth--;
  return value;
}

function half(bits: number): number {
  const sign = bits & 0x8000 ? -1 : 1;
  const e = (bits >> 10) & 0x1f;
  const m = bits & 0x3ff;
  if (e === 0) return sign * m * 2 ** -24;
  if (e === 31) return m ? Number.NaN : sign * Infinity;
  return sign * (1024 + m) * 2 ** (e - 25);
}

function simple(s: CborState, at: number, ai: number): unknown {
  switch (ai) {
    case 20:
      s.offset = at + 1;
      return false;
    case 21:
      s.offset = at + 1;
      return true;
    case 22:
      s.offset = at + 1;
      return null;
    case 23:
      s.offset = at + 1;
      return undefined;
    case 24: {
      need(s, at, 2);
      const v = s.buffer[at + 1];
      if (v < 32) fail('syntax', at, `A two-byte simple value under 32 (${v})`);
      s.offset = at + 2;
      return new CborSimple(v);
    }
    case 25:
      need(s, at, 3);
      s.offset = at + 3;
      return half(s.view.getUint16(at + 1));
    case 26:
      need(s, at, 5);
      s.offset = at + 5;
      return s.view.getFloat32(at + 1);
    case 27:
      need(s, at, 9);
      s.offset = at + 9;
      return s.view.getFloat64(at + 1);
    case 31:
      return fail('syntax', at, 'A break outside an indefinite-length item');
  }
  if (ai < 20) {
    s.offset = at + 1;
    return new CborSimple(ai);
  }
  return fail('syntax', at, `Reserved additional information ${ai}`);
}

function parse(s: CborState): unknown {
  while (true) {
    const at = s.offset;
    need(s, at, 1);
    const b = s.buffer[at];
    const major = b >> 5;
    const ai = b & 31;
    if (major === 7) return simple(s, at, ai);
    const n = argument(s, ai);
    switch (major) {
      case 0:
        if (n === Indefinite) break;
        return n < 0 ? s.big : n;
      case 1:
        if (n === Indefinite) break;
        // -1 - n is safe while n < 2^53 - 1
        return n >= 0 && n < Number.MAX_SAFE_INTEGER ? -1 - n : -1n - (n < 0 ? s.big : BigInt(n));
      case 2:
        return byteString(s, at, n, false);
      case 3:
        return textString(s, at, n);
      case 4:
        return array(s, at, n);
      case 5:
        return map(s, at, n);
      case 6:
        // the self-describe tag is no value: dropped in this loop, so nested ones (an aligned column's padding)
        // take no depth level and no stack
        if (n === CborSelfDescribeTag) continue;
        return tag(s, at, n);
    }
    return fail('syntax', at, `An integer of indefinite length`);
  }
}
