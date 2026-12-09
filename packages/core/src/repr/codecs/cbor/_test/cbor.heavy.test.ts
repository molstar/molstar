/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { categoryColumn, hashNode, type Node } from '../../../tree/index.js';
import { itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { CborCodec } from '../cbor.js';

// Decode throughput, as MessagePack's (msgpack.heavy.test.ts): columns at least 200 MB/s over the bytes of the
// document (the unaligned columns, every byte a copy), a node-heavy document at least 20 MB/s (the parse and the
// checks of many small values). The quick lane runs the same bodies with no bound.

const MinMBps = 200;
const NodeHeavyMBps = 20;
const Repeats = 5;

/** Milliseconds `repeats` decodes of `bytes` may take at `mbps`. */
const budget = (bytes: number, mbps = MinMBps, repeats = Repeats) => (bytes / (mbps * 1e6)) * 1000 * repeats;

/** Many small nodes: strings, numbers, a short column and a category each. */
function nodeHeavy(count: number): Node {
  const children: Node[] = [];
  for (let i = 0; i < count; i++)
    children.push({
      kind: 'row',
      id: `r${i}`,
      params: {
        name: `residue ${i} ä`,
        index: i,
        score: i / 7,
        flags: [true, false, null, i],
        start: new Int32Array([i, i + 1, i + 2]),
        label: categoryColumn(['a', 'b', null, `c${i % 5}`]),
      },
    });
  return { kind: 'doc', children };
}

describe('repr/codecs/cbor throughput', () => {
  itWithin('parses a node-heavy document at NodeHeavyMBps', (within) => {
    const node = nodeHeavy(20_000);
    const bytes = CborCodec.encode(node);
    let last: ReturnType<typeof CborCodec.decode> | undefined;
    within(budget(bytes.length, NodeHeavyMBps), () => {
      for (let k = 0; k < Repeats; k++) last = CborCodec.decode(bytes);
    });
    expect(last?.node).toBeDefined();
    expect(hashNode(last!.node!)).toBe(hashNode(node));
  });

  itWithin('copies unaligned columns at MinMBps', (within) => {
    const f64 = new Float64Array(1_000_000).map((_, i) => i * 0.5);
    const i32 = new Int32Array(1_000_000).map((_, i) => i * 3);
    const node: Node = { kind: 'doc', params: { f64, i32 } };
    const bytes = CborCodec.encode(node);
    // the document placed so that the first payload is aligned to 8 plus two bytes; the second follows it by its key
    // (`i32`, 4 bytes), its tag (2) and its byte-string head (5): 11 bytes, 13 mod 4 is 1, so neither is in place
    const payload = bytes.length - i32.byteLength - 11 - f64.byteLength;
    const shift = (8 - (payload % 8) + 2) % 8;
    const host = new Uint8Array(bytes.length + 16);
    host.set(bytes, shift);
    const input = host.subarray(shift, shift + bytes.length);
    let last: ReturnType<typeof CborCodec.decode> | undefined;
    within(budget(bytes.length), () => {
      for (let k = 0; k < Repeats; k++) last = CborCodec.decode(input);
    });
    const out = last!.node!.params!;
    // booleans: a failing `toBe` on a buffer would print its megabytes
    expect((out.f64 as Float64Array).buffer === host.buffer).toBe(false);
    expect((out.i32 as Int32Array).buffer === host.buffer).toBe(false);
    expect(hashNode(last!.node!)).toBe(hashNode(node));
  });
});
