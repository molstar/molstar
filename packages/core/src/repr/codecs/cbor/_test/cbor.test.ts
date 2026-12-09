/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { decodeCbor } from '../../../../data/cbor/decode.js';
import { CborSimple, CborTag, encodeCbor } from '../../../../data/cbor/encode.js';
import { cborColumnDecoder, cborColumnEncoder } from '../../../../data/cbor/typed-arrays.js';
import { checkCodec, conformanceTrees } from '../../../codec/index.js';
import {
  columnsEqual,
  address,
  bytes,
  CategoryColumn,
  categoryColumn,
  hashNode,
  isBytes,
  type Node,
  pathToPointer,
  quantity,
  revisionOf,
  sym,
} from '../../../tree/index.js';
import { JsonCodec } from '../../json/index.js';
import { MsgPackCodec } from '../../msgpack/index.js';
import { CborCodec, cborCodec, CborTreeTag, DefaultCborTagBase } from '../index.js';

const B = DefaultCborTagBase;
const hex = (b: Uint8Array) => Buffer.from(b).toString('hex');
const node = (map: Record<string, unknown>, base = B) => new CborTag(base + CborTreeTag.node, map);
/** The codes, offsets and paths of decoding `value` written by the plain encoder (no prefix). */
const seen = (value: unknown) =>
  CborCodec.decode(encodeCbor(value)).issues.map((i) => [i.code, i.offset ?? pathToPointer(i.path ?? [])]);

describe('repr/codecs/cbor', () => {
  it('conforms to the codec interface, every typed column a view, with and without the prefix, at another base', () => {
    expect(checkCodec(CborCodec, { views: true })).toEqual([]);
    expect(checkCodec(cborCodec({ selfDescribe: false }), { views: true })).toEqual([]);
    expect(checkCodec(cborCodec({ tagBase: 1000 }), { views: true })).toEqual([]);
  });

  it('is json(x) through CBOR on every conformance tree: json(cbor(x)) is json(x), by revision too', () => {
    for (const { name, node: tree } of conformanceTrees()) {
      const back = CborCodec.decode(CborCodec.encode(tree)).node!;
      expect(JsonCodec.encode(back), name).toBe(JsonCodec.encode(tree));
      expect(revisionOf(back), name).toBe(revisionOf(tree));
      // and MessagePack's reading of the same tree
      expect(hashNode(back), name).toBe(hashNode(MsgPackCodec.decode(MsgPackCodec.encode(tree)).node!));
    }
  });

  it('writes the prefix, then a node as a map under the node tag, keys in order; a record a map with no tag', () => {
    const tree: Node = {
      kind: 'x',
      id: 'a',
      params: { r: { k: 1 } },
      children: [{ kind: 'y' }],
      remarks: [{ type: 'comment', text: 'hi', at: 'head' }],
    };
    const encoded = CborCodec.encode(tree);
    expect(hex(encoded.subarray(0, 6))).toBe(`d9d9f7d9${B.toString(16)}`);
    const plain = decodeCbor(encoded) as CborTag;
    expect(plain.tag).toBe(B);
    const map = plain.value as Record<string, unknown>;
    expect(Object.keys(map)).toEqual(['kind', 'id', 'params', 'children', 'remarks']);
    expect(map.params).toEqual({ r: { k: 1 } });
    expect(map.children).toEqual([new CborTag(B, { kind: 'y' })]);
    expect(map.remarks).toEqual([{ type: 'comment', text: 'hi', at: 'head' }]);
    // no prefix when not asked: the node's tag first
    expect(hex(cborCodec({ selfDescribe: false }).encode({ kind: 'x' }))).toBe(`d9${B.toString(16)}a1646b696e646178`);
    // another base
    expect(decodeCbor(cborCodec({ tagBase: 1000 }).encode({ kind: 'x' }))).toEqual(new CborTag(1000, { kind: 'x' }));
  });

  it("writes CBOR's own atoms as CBOR has them and the tree's under the block", () => {
    const tree: Node = {
      kind: 'x',
      params: {
        nan: Number.NaN,
        nz: -0,
        inf: Number.POSITIVE_INFINITY,
        big: 5n,
        neg: -(2n ** 70n),
        s: sym('ä'),
        q: quantity(-0, 'kT/nm2'),
        a: address('/a/(r :to 2 :from 1)'),
        b: bytes(Uint8Array.of(1, 2)),
        u8: Uint8Array.of(1, 2),
        f32: Float32Array.of(1.5),
        c: categoryColumn(['a', null, 'a']),
      },
    };
    const encoded = CborCodec.encode(tree);
    const params = ((decodeCbor(encoded) as CborTag).value as { params: Record<string, unknown> }).params;
    expect(Object.is(params.nz, -0)).toBe(true);
    expect(params.nan).toBeNaN();
    expect(params.big).toBe(5n);
    expect(params.s).toEqual(new CborTag(B + CborTreeTag.symbol, 'ä'));
    expect(params.q).toEqual(new CborTag(B + CborTreeTag.quantity, [-0, 'kT/nm2']));
    expect(params.a).toEqual(new CborTag(B + CborTreeTag.address, '/a/(r :from 1 :to 2)'));
    expect(params.b).toEqual(Uint8Array.of(1, 2));
    expect(params.u8).toEqual(new CborTag(64, Uint8Array.of(1, 2)));
    expect(params.f32).toEqual(new CborTag(85, Uint8Array.of(0, 0, 0xc0, 0x3f)));
    expect(params.c).toEqual(
      new CborTag(B + CborTreeTag.category, [
        ['a'],
        new CborTag(78, Uint8Array.of(0, 0, 0, 0, 255, 255, 255, 255, 0, 0, 0, 0)),
      ]),
    );
    // the half floats on the wire
    expect(hex(encoded)).toContain('636e616ef97e00');
    const back = CborCodec.decode(encoded).node!;
    expect(hashNode(back)).toBe(hashNode(tree));
    expect(isBytes(back.params!.b)).toBe(true);
    expect(back.params!.u8).toBeInstanceOf(Uint8Array);
    expect(back.params!.c).toBeInstanceOf(CategoryColumn);
  });

  it("reads a foreign encoder's choices: big-endian columns, half and single floats, a wide integer, indefinite lengths", () => {
    const be = new CborTag(82, Uint8Array.of(0x3f, 0xf8, 0, 0, 0, 0, 0, 0));
    const doc = (params: Uint8Array) =>
      Uint8Array.of(
        0xd9,
        B >> 8,
        B & 255,
        0xbf,
        0x64,
        ...Buffer.from('kind'),
        0x61,
        0x78,
        0x66,
        ...Buffer.from('params'),
        ...params,
        0xff,
      );
    const back = CborCodec.decode(doc(encodeCbor({ be, w: 2 ** 60 }))).node!;
    expect(Array.from(back.params!.be as Float64Array)).toEqual([1.5]);
    expect(back.params!.w).toBe(2 ** 60);
    const halves = Uint8Array.of(0xa2, 0x61, 0x68, 0xf9, 0x3e, 0x00, 0x61, 0x73, 0xfa, 0x47, 0xc3, 0x50, 0x00);
    expect(CborCodec.decode(doc(halves)).node!.params).toEqual({ h: 1.5, s: 100000 });
    // an integer past 2^53 is a bigint
    const wide = Uint8Array.of(0xa1, 0x61, 0x69, 0x1b, 0, 0x20, 0, 0, 0, 0, 0, 1);
    expect(CborCodec.decode(doc(wide)).node!.params!.i).toBe(2n ** 53n + 1n);
  });

  it('refuses a tag the tree has no value for: repr.codec.cbor.tag at the tag', () => {
    expect(seen(node({ kind: 'x', params: { a: new CborTag(1, 0) } }))).toEqual([['repr.codec.cbor.tag', 21]]);
    // a spare of the block
    expect(seen(node({ kind: 'x', params: { a: new CborTag(B + 5, 0) } }))).toEqual([['repr.codec.cbor.tag', 21]]);
    for (const t of [67, 71, 75, 79, 80, 83, 84, 87, 76])
      expect(seen(node({ kind: 'x', params: { a: new CborTag(t, new Uint8Array(16)) } })), String(t)).toEqual([
        ['repr.codec.cbor.tag', 21],
      ]);
    // a document written at another base
    expect(seen(node({ kind: 'x' }, 1000))).toEqual([['repr.codec.cbor.tag', 0]]);
  });

  it('reports a known tag over content that does not read as repr.tree.value.tag, with its path', () => {
    const at = (a: unknown) => seen(node({ kind: 'x', params: { a } }));
    const tag = [['repr.tree.value.tag', '/params/a']];
    expect(at(new CborTag(B + CborTreeTag.symbol, 1))).toEqual(tag);
    expect(at(new CborTag(B + CborTreeTag.quantity, [1]))).toEqual(tag);
    expect(at(new CborTag(B + CborTreeTag.quantity, [1, '3x']))).toEqual(tag);
    expect(at(new CborTag(B + CborTreeTag.address, 'a'))).toEqual(tag);
    expect(at(new CborTag(B + CborTreeTag.category, [['a'], [0]]))).toEqual(tag);
    expect(at(new CborTag(B + CborTreeTag.category, [['a'], cborColumnEncoder(Int32Array.of(1))]))).toEqual(tag);
    expect(at(new CborTag(78, Uint8Array.of(1, 2, 3)))).toEqual(tag);
    expect(at(new CborTag(B, 'not a map'))).toEqual(tag);
    expect(at(new CborTag(B + CborTreeTag.quantity, [1, 'uM']))).toEqual([]);
  });

  it("refuses a remark's data that is a tag, not a record, at the data's path", () => {
    const remark = (data: unknown) => seen(node({ kind: 'x', remarks: [{ type: 'c', at: 'head', data }] }));
    const at = '/remarks/0/data';
    expect(remark(new CborTag(B, {}))).toEqual([['repr.tree.node.shape', at]]);
    expect(remark(new CborTag(B + CborTreeTag.symbol, 1))).toEqual([['repr.tree.value.tag', at]]);
    expect(remark(new CborTag(B + CborTreeTag.symbol, 'a'))).toEqual([['repr.tree.node.shape', at]]);
    const category = new CborTag(B + CborTreeTag.category, [['a'], cborColumnEncoder(Int32Array.of(0))]);
    expect(remark(category)).toEqual([['repr.tree.node.shape', at]]);
    expect(remark({ k: 1 })).toEqual([]);
  });

  it('names the node tag it expected when a node has none', () => {
    const [issue] = CborCodec.decode(encodeCbor({ kind: 'x' })).issues;
    expect(issue.code).toBe('repr.tree.node.shape');
    expect(issue.hint).toContain(String(B));
    expect(cborCodec({ tagBase: 1000 }).decode(encodeCbor({ kind: 'x' })).issues[0].hint).toContain('1000');
  });

  it('refuses what is not a tree, with issues and never a throw', () => {
    const codes = (b: Uint8Array) => CborCodec.decode(b).issues.map((i) => [i.code, i.offset]);
    expect(codes(new Uint8Array(0))).toEqual([['repr.codec.cbor.syntax', 0]]);
    expect(codes(Uint8Array.of(0xff))).toEqual([['repr.codec.cbor.syntax', 0]]);
    const good = CborCodec.encode({ kind: 'x' });
    expect(codes(good.subarray(0, good.length - 1))[0][0]).toBe('repr.codec.cbor.syntax');
    expect(codes(Uint8Array.of(...good, 0))).toEqual([['repr.codec.cbor.syntax', good.length]]);
    // a node with no tag, a record with `kind`, a simple value
    expect(seen({ kind: 'x' })).toEqual([['repr.tree.node.shape', '']]);
    expect(seen(node({ kind: 'x', params: { r: { kind: 'y' } } }))).toEqual([
      ['repr.tree.value.reserved_key', '/params/r/kind'],
    ]);
    expect(seen(node({ kind: 'x', params: { s: new CborSimple(99) } }))).toEqual([
      ['repr.tree.value.shape', '/params/s'],
    ]);
    expect(seen(node({ kind: 'x', params: [undefined] }))).toEqual([['repr.tree.node.shape', '/params']]);
    // an operator node with an id or children, by its kind, with args or without
    expect(seen(node({ kind: 'x', params: { t: node({ kind: '>', id: 'a' }) } }))).toEqual([
      ['repr.tree.node.shape', '/params/t/id'],
    ]);
    expect(seen(node({ kind: '?', children: [node({ kind: 'x' })] }))).toEqual([['repr.tree.node.shape', '/children']]);
    // one fault, one issue: the by-kind one, never also the args-based one
    expect(seen(node({ kind: '->', id: 'a', args: [1] }))).toEqual([['repr.tree.node.shape', '/id']]);
    expect(CborCodec.decode(encodeCbor(node({ kind: '?', args: [] })))).toEqual({ node: { kind: '?' }, issues: [] });
  });

  it('refuses undefined (f7) as a value and under every node key, written as raw bytes', () => {
    // the plain encoder leaves out a key whose value is undefined: these bytes are written by hand
    const str = (t: string) => [0x60 | t.length, ...Buffer.from(t)];
    const raw = (...entries: number[][]) =>
      Uint8Array.from([
        0xd9,
        B >> 8,
        B & 255,
        0xa0 | (entries.length + 1),
        ...str('kind'),
        ...str('x'),
        ...entries.flat(),
      ]);
    const issues = (b: Uint8Array) => CborCodec.decode(b).issues.map((i) => [i.code, pathToPointer(i.path ?? [])]);
    expect(issues(raw([...str('params'), 0xa1, ...str('u'), 0xf7]))).toEqual([['repr.tree.value.shape', '/params/u']]);
    expect(issues(raw([...str('args'), 0x81, 0xf7]))).toEqual([['repr.tree.value.shape', '/args/0']]);
    for (const key of ['id', 'params', 'custom', 'children', 'args', 'remarks'])
      expect(issues(raw([...str(key), 0xf7])), key).toEqual([['repr.tree.value.shape', `/${key}`]]);
  });

  it('reports a key given twice and a key not a text string with its offset', () => {
    const str = (t: string) => [0x60 | t.length, ...Buffer.from(t)];
    const head = [0xd9, B >> 8, B & 255];
    const codes = (...body: number[]) => CborCodec.decode(Uint8Array.from(body)).issues.map((i) => [i.code, i.offset]);
    expect(codes(...head, 0xa2, ...str('kind'), ...str('x'), ...str('kind'), ...str('y'))).toEqual([
      ['repr.codec.cbor.duplicate_key', 11],
    ]);
    expect(codes(...head, 0xa2, ...str('kind'), ...str('x'), 0x01, 0x02)).toEqual([['repr.codec.cbor.key_type', 11]]);
  });

  it('bounds the depth', () => {
    let tree: Node = { kind: 'x' };
    for (let i = 0; i < 600; i++) tree = { kind: 'x', children: [tree] };
    expect(CborCodec.decode(CborCodec.encode(tree)).issues.map((i) => i.code)).toEqual(['repr.tree.depth_exceeded']);
    const deep = new Uint8Array(100_001).fill(0x81);
    deep[100_000] = 0xf6;
    expect(CborCodec.decode(deep).issues.map((i) => i.code)).toEqual(['repr.tree.depth_exceeded']);
  });

  it('decodes a column in place where aligned, one copy where not, a NaN column always copied; never writes its input', () => {
    for (const column of [new Float64Array(100).map((_, i) => i + 0.5), Float32Array.of(1, Number.NaN, 2)]) {
      const encoded = CborCodec.encode({ kind: 'x', params: { c: column } });
      const payload = encoded.length - column.byteLength;
      const size = column.BYTES_PER_ELEMENT;
      // a payload bit on the NaN, as a foreign encoder may write it
      if (column.length === 3) encoded[payload + 4] = 0x01;
      const pad = (size - (payload % size)) % size;
      for (const [shift, aligned] of [
        [pad, !column.some(Number.isNaN)],
        [pad + 1, false],
      ] as const) {
        const host = new Uint8Array(encoded.length + 16);
        host.set(encoded, shift);
        const input = host.subarray(shift, shift + encoded.length);
        const before = host.slice();
        const out = CborCodec.decode(input).node!;
        hashNode(out);
        expect(host).toEqual(before);
        expect((out.params!.c as Float64Array).buffer === host.buffer, `shift ${shift}`).toBe(aligned);
      }
    }
  });

  it('scans a float view once while decoding: marked canonical, not scanned again by the hash or equality', () => {
    for (const column of [Float64Array.of(0.5, -0, Number.POSITIVE_INFINITY), Float32Array.of(1.5, -2, -0)]) {
      const tree: Node = { kind: 'x', params: { c: column } };
      const input = CborCodec.encode(tree);
      const host = input;
      const out = CborCodec.decode(input).node!;
      const c = out.params!.c as Float64Array | Float32Array;
      expect(c.buffer === host.buffer).toBe(true);
      // a payload NaN put under the view after (never done to an input the tree holds): not made canonical, so the
      // view was not scanned again
      const word = new DataView(c.buffer, c.byteOffset);
      const at = column instanceof Float32Array ? 0 : 4;
      const was = word.getUint32(at, true);
      word.setUint32(at, 0x7ff80001, true);
      const nan = column.slice();
      nan[0] = Number.NaN;
      expect(columnsEqual(c, nan)).toBe(false);
      word.setUint32(at, was, true);
      expect(hashNode(out)).toBe(hashNode(tree));
    }
  });

  it("writes a category's codes aligned inside its tag, after text of every length 0-7", () => {
    for (let n = 0; n < 8; n++) {
      const encoded = CborCodec.encode({
        kind: 'x',
        params: { a: 'a'.repeat(n), c: categoryColumn(['p', null, 'q']) },
      });
      const plain = decodeCbor(encoded, { tags: cborColumnDecoder }) as CborTag;
      const category = (plain.value as { params: { c: CborTag } }).params.c;
      expect(category.tag).toBe(B + CborTreeTag.category);
      const codes = (category.value as [string[], Int32Array])[1];
      expect(codes).toBeInstanceOf(Int32Array);
      expect(codes.buffer === encoded.buffer, `after ${n}`).toBe(true);
      expect(Array.from(codes)).toEqual([0, -1, 1]);
    }
  });

  it("decodes a category's canonical codes as a view of its input; a foreign category not canonical is rebuilt", () => {
    for (let n = 0; n < 8; n++) {
      const tree: Node = { kind: 'x', params: { a: 'a'.repeat(n), c: categoryColumn(['p', null, 'q', 'p']) } };
      const input = CborCodec.encode(tree);
      const out = CborCodec.decode(input).node!;
      const c = out.params!.c as CategoryColumn;
      expect(c.codes.buffer === input.buffer, `after ${n}`).toBe(true);
      expect(hashNode(out)).toBe(hashNode(tree));
    }
    // out of first-use order with an unused entry, as a foreign encoder may write it
    const foreign = encodeCbor(
      node({
        kind: 'x',
        params: {
          c: new CborTag(B + CborTreeTag.category, [['q', 'p', 'r'], cborColumnEncoder(Int32Array.of(1, -1, 0, 1))]),
        },
      }),
    );
    const out = CborCodec.decode(foreign).node!;
    const c = out.params!.c as CategoryColumn;
    expect(c.dict).toEqual(['p', 'q']);
    expect(Array.from(c.codes)).toEqual([0, -1, 1, 0]);
    expect(c.codes.buffer === foreign.buffer).toBe(false);
    expect(hashNode(out)).toBe(hashNode({ kind: 'x', params: { c: categoryColumn(['p', null, 'q', 'p']) } }));
  });

  it('decodes a 10^6-row float32 column as a view after odd-length content, no copy', { tags: ['medium'] }, () => {
    const column = new Float32Array(1_000_000).map((_, i) => i * 0.25);
    const tree: Node = { kind: 'x', params: { a: 'odd', c: column } };
    const encoded = CborCodec.encode(tree);
    const out = CborCodec.decode(encoded).node!;
    const c = out.params!.c as Float32Array;
    // a boolean: a failing `toBe` on a buffer would print its megabytes
    expect(c.buffer === encoded.buffer).toBe(true);
    expect(c.byteOffset % 4).toBe(0);
    expect(c.length).toBe(1_000_000);
    expect(hashNode(out)).toBe(hashNode(tree));
  });

  it("takes its default block from IANA's first-come first-served range, three-byte heads, aligned", () => {
    expect(B).toBe(45504);
    expect(B).toBeGreaterThanOrEqual(32768);
    expect(B + 7).toBeLessThan(65536);
    expect(B % 8).toBe(0);
    expect(hex(cborCodec({ selfDescribe: false }).encode({ kind: 'x' })).slice(0, 6)).toBe('d9b1c0');
  });

  it('refuses to encode a lone surrogate and refuses a tag block over the tags CBOR defines', () => {
    expect(() => CborCodec.encode({ kind: 'x', params: { a: 'a\ud800' } })).toThrow(/surrogate/);
    expect(() => CborCodec.encode({ kind: 'x', params: { c: categoryColumn(['\udc00']) } })).toThrow(/surrogate/);
    for (const tagBase of [0, 60, 80, 55795, -1, 1.5]) expect(() => cborCodec({ tagBase }), String(tagBase)).toThrow();
    expect(() => cborCodec({ tagBase: 88 })).not.toThrow();
  });

  it('never throws over a seeded fuzz of mutated trees', () => {
    let seed = 99;
    const rand = () => {
      seed = (seed * 1103515245 + 12345) & 0x7fffffff;
      return seed / 0x7fffffff;
    };
    const seeds = conformanceTrees()
      .slice(0, 12)
      .map((t) => CborCodec.encode(t.node));
    let read = 0;
    for (let i = 0; i < 3000; i++) {
      const input = seeds[i % seeds.length].slice();
      for (let e = 0; e < 1 + Math.floor(rand() * 3); e++)
        input[Math.floor(rand() * input.length)] = Math.floor(rand() * 256);
      const decoded = CborCodec.decode(rand() < 0.2 ? input.subarray(0, Math.floor(rand() * input.length)) : input);
      if (decoded.node) read++;
      else expect(decoded.issues.length).toBeGreaterThan(0);
    }
    expect(read).toBeGreaterThan(0);
  });
});
