/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Relative text in every codec (_spec/README.md "Codecs"): JSON's `$addr`, the S-expression's tagged form, MessagePack's
// `0x1d` and CBOR's address tag read relative text, from bytes and texts written here by hand (no encoder under test
// wrote them), and keep it through a round trip by both hashes.

import { describe, expect, it } from 'vitest';
import { CborCodec } from '../../codecs/cbor/index.js';
import { JsonCodec } from '../../codecs/json/index.js';
import { MsgPackCodec } from '../../codecs/msgpack/index.js';
import { sexprCodec } from '../../codecs/sexpr/index.js';
import { address, hashNode, hashRemarks, isAddressAtom, type Node, type Value } from '../../tree/index.js';

const utf8 = (s: string) => [...new TextEncoder().encode(s)];
const anyOf = (n: Node | undefined): Value | undefined => n?.params?.any;
const text = (v: Value | undefined) => (isAddressAtom(v) ? v.text : undefined);

describe('relative text in every codec', () => {
  it("JSON's $addr", () => {
    const r = JsonCodec.decode('{"kind":"doc","params":{"any":{"$addr":"../a/(r :to 2 :from 1)"}}}');
    expect(r.issues).toEqual([]);
    expect(text(anyOf(r.node))).toBe('../a/(r :from 1 :to 2)');
    expect(JsonCodec.decode('{"kind":"doc","params":{"any":{"$addr":"./"}}}').issues.map((i) => i.code)).toEqual([
      'repr.tree.address.syntax',
    ]);
  });

  it("the S-expression's tagged form, in both dialects", () => {
    for (const atoms of ['strings', 'typed'] as const) {
      const r = sexprCodec({ atoms }).decode('(doc :any (:$addr "./x"))');
      expect(r.issues, atoms).toEqual([]);
      expect(text(anyOf(r.node)), atoms).toBe('./x');
    }
  });

  it("MessagePack's 0x1d", () => {
    // {kind: "doc", params: {any: ext 0x1d "../a"}}, fixext4
    const bytes = Uint8Array.of(
      0x82,
      0xa4,
      ...utf8('kind'),
      0xa3,
      ...utf8('doc'),
      0xa6,
      ...utf8('params'),
      0x81,
      0xa3,
      ...utf8('any'),
      0xd6,
      0x1d,
      ...utf8('../a'),
    );
    const r = MsgPackCodec.decode(bytes);
    expect(r.issues).toEqual([]);
    expect(text(anyOf(r.node))).toBe('../a');
  });

  it("CBOR's address tag", () => {
    // node tag 45504 over {kind: "doc", params: {any: tag 45507 "./a"}}, no prefix
    const bytes = Uint8Array.of(
      0xd9,
      0xb1,
      0xc0,
      0xa2,
      0x64,
      ...utf8('kind'),
      0x63,
      ...utf8('doc'),
      0x66,
      ...utf8('params'),
      0xa1,
      0x63,
      ...utf8('any'),
      0xd9,
      0xb1,
      0xc3,
      0x63,
      ...utf8('./a'),
    );
    const r = CborCodec.decode(bytes);
    expect(r.issues).toEqual([]);
    expect(text(anyOf(r.node))).toBe('./a');
  });

  it('every codec keeps relative atoms through a round trip, by both hashes', () => {
    const tree: Node = {
      kind: 'doc',
      params: { any: [address('.'), address('..'), address('../../c/*'), address('./a/(r :from 1)')] },
      custom: { see: address('../x') },
      children: [{ kind: 'item', id: 'i', remarks: [{ type: 'editor', data: { at: address('./y') }, at: 'head' }] }],
    };
    for (const codec of [
      JsonCodec,
      MsgPackCodec,
      CborCodec,
      sexprCodec({ stored: true }),
      sexprCodec({ atoms: 'typed', stored: true }),
    ]) {
      const c = codec as unknown as {
        id: string;
        encode(n: Node): unknown;
        decode(x: unknown): { node?: Node; issues: readonly unknown[] };
      };
      const back = c.decode(c.encode(tree));
      expect(back.issues, c.id).toEqual([]);
      expect(hashNode(back.node!), c.id).toBe(hashNode(tree));
      expect(hashRemarks(back.node!), c.id).toBe(hashRemarks(tree));
    }
  });
});
