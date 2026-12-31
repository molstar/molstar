/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Base-64 (RFC 4648 §4, the standard alphabet, padded), strict on read: one text a byte string, so a reader that
// writes back what it read gives the same text.

/** The base-64 text of bytes, padded. */
export function toBase64(data: Uint8Array): string {
  let binary = '';
  // in chunks: `fromCharCode` takes its arguments on the stack
  for (let i = 0; i < data.length; i += 0x8000)
    binary += String.fromCharCode.apply(null, data.subarray(i, i + 0x8000) as unknown as number[]);
  return btoa(binary);
}

// (of whole fours, asked by the length: a repeated group of four overflows the stack at some megabytes)
const Base64 = /^[A-Za-z0-9+/]*={0,2}$/;
const Alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';

/**
 * The bytes of base-64 text, strictly: padded, no space, and the bits the padding leaves unused zero (`AQ==`, never
 * `AR==`, which would read as the same byte); undefined when it is not.
 */
export function fromBase64(text: string): Uint8Array | undefined {
  if (text.length % 4 || !Base64.test(text)) return undefined;
  const pad = text.endsWith('==') ? 2 : text.endsWith('=') ? 1 : 0;
  if (pad) {
    const last = Alphabet.indexOf(text[text.length - pad - 1]);
    if (last & (pad === 2 ? 0x0f : 0x03)) return undefined;
  }
  const binary = atob(text);
  const out = new Uint8Array(binary.length);
  for (let i = 0; i < binary.length; i++) out[i] = binary.charCodeAt(i);
  return out;
}
