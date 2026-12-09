/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// CBOR's encoder (RFC 8949), modelled on `data/msgpack`'s: definite lengths only, two passes (the exact size, then the
// bytes), an extension hook for the values it does not know. JS values map to CBOR as:
//   null, undefined, booleans    the simple values (f6, f7, f4, f5)
//   a number                     an integer (major 0, 1) when a safe integer and not -0, else a float64; NaN (one:
//                                f97e00), ±Infinity and -0 half-precision
//   a bigint                     a bignum (tag 2, 3) always, so it reads back a bigint
//   a string                     a text string (UTF-8; a lone surrogate throws)
//   a Uint8Array                 a byte string (unless the hook claims it)
//   an array                     an array
//   a plain object               a map of its own string keys in `Object.keys` order (integer-like keys first, as JS
//                                orders them, then insertion order; a key whose value is undefined is left out, as
//                                JSON.stringify does); any other object (a class instance, a Date) the hook's
//   CborTag, CborSimple          the tag over its content, the simple value
//   CborAligned                  the tag over its byte string, padded so the bytes start aligned (below)

import { utf8ByteCount, utf8Write } from '../../util/utf8.js';

/** A tagged item: the tag number and its content. Also what the decoder gives for a tag no hook decoded. */
export class CborTag {
  constructor(
    readonly tag: number,
    readonly value: unknown,
  ) {}
}

/**
 * A tag over a byte string whose bytes start at a multiple of `alignment` (1, 2, 4 or 8) from the document's start,
 * the self-describe prefix included, so a reader of an aligned input takes them in place (repr/_spec/codecs.md
 * "Codecs", CBOR). The encoder nests the fewest self-describe tags (55799, three bytes each) over the tag that align
 * them: 0 to 7, as 3 and 8 share no factor, so 3k reaches every residue modulo 8; aligned bytes get none. Every reader
 * drops the self-describe tag, so the padding is no value. Placed where it is written, never once per object: one
 * object at two offsets is padded for each.
 */
export class CborAligned {
  constructor(
    readonly tag: number,
    readonly bytes: Uint8Array,
    readonly alignment: number,
  ) {
    if (alignment !== 1 && alignment !== 2 && alignment !== 4 && alignment !== 8)
      throw new Error(`An alignment is 1, 2, 4 or 8 bytes, not ${alignment}`);
  }
}

/** A simple value with no JS counterpart (0–19, 32–255). */
export class CborSimple {
  constructor(readonly value: number) {}
}

/** The tag that marks a CBOR document (RFC 8949 §3.4.6), `d9d9f7`. */
export const CborSelfDescribeTag = 55799;

/**
 * Asked for every object (arrays and byte strings included) before it is encoded, once: a returned tag is written
 * over its content, which is encoded as any value (asking the hook again), except a `Uint8Array` content, which is
 * always its byte string (a typed array's bytes, written where they lie); a returned `CborAligned` is placed, padded,
 * wherever the object is written.
 */
export type CborTagEncoder = (value: object) => CborTag | CborAligned | undefined;

export interface CborEncodeOptions {
  /** The hook for values the encoder does not know (`cborColumnEncoder` for typed arrays). */
  readonly tags?: CborTagEncoder;
  /** Start with the self-describe tag (55799), so a reader tells CBOR from other formats by its first bytes. */
  readonly selfDescribe?: boolean;
}

export function encodeCbor(value: unknown, options?: CborEncodeOptions): Uint8Array {
  const claimed = new Map<object, CborTag | CborAligned>();
  const tags = options?.tags;
  const prefix = options?.selfDescribe ? 3 : 0;
  // offsets from the document's start, the prefix included: where an aligned value lands
  const bytes = new Uint8Array(prefix + sizeOf(value, { tags, claimed, path: new Set() }, prefix));
  const w: Writer = { bytes, view: new DataView(bytes.buffer), offset: 0, claimed };
  if (prefix) writeHead(w, 6, CborSelfDescribeTag);
  write(w, value);
  // the two passes place every value alike: a size that is not what was written is the encoder's own error
  if (w.offset !== bytes.length) throw new Error(`CBOR: ${w.offset} bytes written of ${bytes.length} sized (internal)`);
  return bytes;
}

interface Writer {
  readonly bytes: Uint8Array;
  readonly view: DataView;
  offset: number;
  /** The hook's answers from the size pass, so the write pass does not ask again. */
  readonly claimed: Map<object, CborTag | CborAligned>;
}

const TwoTo32 = 0x100000000;

function headSize(n: number) {
  if (n < 24) return 1;
  if (n < 0x100) return 2;
  if (n < 0x10000) return 3;
  if (n < TwoTo32) return 5;
  return 9;
}

/** A head: the major type and its argument, `n` a non-negative safe integer, in the fewest bytes. */
function writeHead(w: Writer, major: number, n: number) {
  const m = major << 5;
  const o = w.offset;
  if (n < 24) {
    w.bytes[o] = m | n;
    w.offset = o + 1;
  } else if (n < 0x100) {
    w.bytes[o] = m | 24;
    w.bytes[o + 1] = n;
    w.offset = o + 2;
  } else if (n < 0x10000) {
    w.bytes[o] = m | 25;
    w.view.setUint16(o + 1, n);
    w.offset = o + 3;
  } else if (n < TwoTo32) {
    w.bytes[o] = m | 26;
    w.view.setUint32(o + 1, n);
    w.offset = o + 5;
  } else {
    w.bytes[o] = m | 27;
    w.view.setUint32(o + 1, Math.floor(n / TwoTo32));
    w.view.setUint32(o + 5, n >>> 0);
    w.offset = o + 9;
  }
}

/** Throws on a lone surrogate: UTF-8 cannot hold it, and the string would not come back. */
function assertWellFormed(text: string) {
  if (!(text as unknown as { isWellFormed(): boolean }).isWellFormed())
    throw new Error('A string holds a lone surrogate, which UTF-8 cannot encode');
}

/** The big-endian bytes of a bignum's magnitude, no leading zero (0n: none). */
function bignumBytes(value: bigint): Uint8Array {
  const n = value < 0n ? -1n - value : value;
  if (n === 0n) return new Uint8Array(0);
  let hex = n.toString(16);
  if (hex.length & 1) hex = '0' + hex;
  const out = new Uint8Array(hex.length / 2);
  for (let i = 0; i < out.length; i++) out[i] = parseInt(hex.substring(2 * i, 2 * i + 2), 16);
  return out;
}

/** An integer head for a safe integer that is not -0, else a float. */
function isCborInteger(value: number) {
  return Number.isSafeInteger(value) && !Object.is(value, -0);
}

/** As JSON.stringify, an object's keys whose value is undefined are left out. */
function definedKeys(value: object): string[] {
  const keys = Object.keys(value);
  const out: string[] = [];
  for (const k of keys) if ((value as Record<string, unknown>)[k] !== undefined) out.push(k);
  return out;
}

function tagHeadSize(tag: number) {
  if (!Number.isSafeInteger(tag) || tag < 0) throw new Error(`A CBOR tag is a non-negative integer, not ${tag}`);
  return headSize(tag);
}

/**
 * The self-describe tags nested over `value` written at offset `at`: the fewest that put its bytes at a multiple of its
 * alignment. The one placement both passes use, the size pass at its running offset and the write pass at its own.
 */
function alignedPadding(value: CborAligned, at: number): number {
  const payload = at + tagHeadSize(value.tag) + headSize(value.bytes.byteLength);
  for (let k = 0; k < 8; k++) if ((payload + 3 * k) % value.alignment === 0) return k;
  throw new Error(`No padding aligns to ${value.alignment}`);
}

function alignedSize(value: CborAligned, at: number): number {
  const n = value.bytes.byteLength;
  return 3 * alignedPadding(value, at) + tagHeadSize(value.tag) + headSize(n) + n;
}

function simpleSize(value: number) {
  // 24-31 are not simple values: 24 is the one-byte form's head, 25-31 floats, reserved and break
  if (!Number.isInteger(value) || value < 0 || value > 255 || (value >= 24 && value < 32))
    throw new Error(`Not a CBOR simple value: ${value}`);
  return value < 24 ? 1 : 2;
}

function unknownObject(value: object): never {
  throw new Error(`CBOR cannot encode a ${value.constructor?.name ?? 'value'} without a tag encoder that claims it`);
}

/** The size pass's state: the hook, its answers, and the containers being walked (a cycle's guard). */
interface Sizer {
  readonly tags: CborTagEncoder | undefined;
  readonly claimed: Map<object, CborTag | CborAligned>;
  readonly path: Set<object>;
}

/** The size of `value` written at offset `at` (an aligned value's padding depends on it). */
function sizeOf(value: unknown, s: Sizer, at: number): number {
  switch (typeof value) {
    case 'string': {
      assertWellFormed(value);
      const length = utf8ByteCount(value);
      return headSize(length) + length;
    }
    case 'number':
      if (isCborInteger(value)) return headSize(value < 0 ? -1 - value : value);
      // NaN, ±Infinity and -0 as half-precision, else a float64
      return Number.isFinite(value) && !Object.is(value, -0) ? 9 : 3;
    case 'boolean':
    case 'undefined':
      return 1;
    case 'bigint': {
      const length = bignumBytes(value).length;
      return 1 + headSize(length) + length;
    }
    case 'object': {
      if (value === null) return 1;
      if (s.path.has(value)) throw new Error('CBOR cannot encode a cyclic value: it contains itself');
      s.path.add(value);
      let size: number;
      const t = s.tags?.(value);
      if (t) {
        s.claimed.set(value, t);
        size = taggedSize(t, s, at);
      } else size = objectSize(value, s, at);
      s.path.delete(value);
      return size;
    }
  }
  throw new Error(`CBOR cannot encode a ${typeof value}`);
}

function taggedSize(t: CborTag | CborAligned, s: Sizer, at: number): number {
  if (t instanceof CborAligned) return alignedSize(t, at);
  const head = tagHeadSize(t.tag);
  const content = t.value;
  if (content instanceof Uint8Array) return head + headSize(content.byteLength) + content.byteLength;
  return head + sizeOf(content, s, at + head);
}

function objectSize(value: object, s: Sizer, at: number): number {
  if (value instanceof Uint8Array) return headSize(value.byteLength) + value.byteLength;
  if (Array.isArray(value)) {
    let size = headSize(value.length);
    for (let i = 0; i < value.length; i++) size += sizeOf(value[i], s, at + size);
    return size;
  }
  if (value instanceof CborTag || value instanceof CborAligned) return taggedSize(value, s, at);
  if (value instanceof CborSimple) return simpleSize(value.value);
  // a map is a plain object: a class instance, a Date, a RegExp, a typed array or a Map is the hook's to claim
  const proto = Object.getPrototypeOf(value);
  if (proto !== Object.prototype && proto !== null) unknownObject(value);
  const keys = definedKeys(value);
  let size = headSize(keys.length);
  for (const key of keys) {
    size += sizeOf(key, s, at + size);
    size += sizeOf((value as any)[key], s, at + size);
  }
  return size;
}

function writeString(w: Writer, text: string) {
  const length = utf8ByteCount(text);
  writeHead(w, 3, length);
  utf8Write(w.bytes, w.offset, text);
  w.offset += length;
}

function writeBytes(w: Writer, data: Uint8Array) {
  writeHead(w, 2, data.byteLength);
  w.bytes.set(data, w.offset);
  w.offset += data.byteLength;
}

function writeHalf(w: Writer, bits: number) {
  w.bytes[w.offset] = 0xf9;
  w.view.setUint16(w.offset + 1, bits);
  w.offset += 3;
}

function writeNumber(w: Writer, value: number) {
  if (isCborInteger(value)) {
    if (value >= 0) writeHead(w, 0, value);
    else writeHead(w, 1, -1 - value);
  } else if (Number.isNaN(value)) writeHalf(w, 0x7e00);
  else if (value === Infinity) writeHalf(w, 0x7c00);
  else if (value === -Infinity) writeHalf(w, 0xfc00);
  else if (Object.is(value, -0)) writeHalf(w, 0x8000);
  else {
    w.bytes[w.offset] = 0xfb;
    w.view.setFloat64(w.offset + 1, value);
    w.offset += 9;
  }
}

function writeContent(w: Writer, content: unknown) {
  if (content instanceof Uint8Array) writeBytes(w, content);
  else write(w, content);
}

function writeTagged(w: Writer, t: CborTag | CborAligned) {
  if (t instanceof CborAligned) {
    for (let k = alignedPadding(t, w.offset); k > 0; k--) writeHead(w, 6, CborSelfDescribeTag);
    writeHead(w, 6, t.tag);
    writeBytes(w, t.bytes);
  } else {
    writeHead(w, 6, t.tag);
    writeContent(w, t.value);
  }
}

function write(w: Writer, value: unknown): void {
  switch (typeof value) {
    case 'string':
      writeString(w, value);
      return;
    case 'number':
      writeNumber(w, value);
      return;
    case 'boolean':
      w.bytes[w.offset++] = value ? 0xf5 : 0xf4;
      return;
    case 'undefined':
      w.bytes[w.offset++] = 0xf7;
      return;
    case 'bigint':
      writeHead(w, 6, value < 0n ? 3 : 2);
      writeBytes(w, bignumBytes(value));
      return;
  }
  if (value === null) {
    w.bytes[w.offset++] = 0xf6;
    return;
  }
  const obj = value as object;
  const t = w.claimed.get(obj);
  if (t) {
    writeTagged(w, t);
  } else if (obj instanceof Uint8Array) {
    writeBytes(w, obj);
  } else if (Array.isArray(obj)) {
    writeHead(w, 4, obj.length);
    for (let i = 0; i < obj.length; i++) write(w, obj[i]);
  } else if (obj instanceof CborTag || obj instanceof CborAligned) {
    writeTagged(w, obj);
  } else if (obj instanceof CborSimple) {
    writeHead(w, 7, obj.value);
  } else {
    const keys = definedKeys(obj);
    writeHead(w, 5, keys.length);
    for (const key of keys) {
      writeString(w, key);
      write(w, (obj as any)[key]);
    }
  }
}
