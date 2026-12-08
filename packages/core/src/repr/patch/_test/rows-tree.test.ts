/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import type { Codec } from '../../codec/index.js';
import { cborCodec } from '../../codecs/cbor/index.js';
import { JsonCodec } from '../../codecs/json/index.js';
import { MsgPackCodec } from '../../codecs/msgpack/index.js';
import { SexprCodec } from '../../codecs/sexpr/index.js';
import {
  AnyPatchLanguage,
  applyPatch,
  type Patch,
  patchFromNode,
  patchLanguage,
  patchToNode,
  type SetRowsOp,
} from '../../patch.js';
import { validate } from '../../schema/index.js';
import { categoryColumn, type Node, revisionOf } from '../../tree/index.js';
import { PatchConformanceLanguage } from '../conformance.js';

// The patch tree of `set-rows` (_spec/patches.md "Patches", The patch as a tree): `(set-rows :at … :key … :from …
// :count … :values …)` or `:rows (:$column int32 …)`, read back by `patchFromNode` through every codec.

const ops: SetRowsOp[] = [
  { op: 'set-rows', at: ['a'], key: 'pos', rows: { from: 10, count: 3 }, values: Float32Array.of(1.5, -0, 3) },
  {
    op: 'set-rows',
    at: ['a', 'b'],
    key: 'n',
    rows: { rows: Int32Array.of(0, 4) },
    values: categoryColumn(['x', null]),
  },
  {
    op: 'set-rows',
    at: [],
    key: 't',
    where: 'custom',
    path: ['cols', 0, 'y'],
    rows: { rows: Int32Array.of(7) },
    values: Uint16Array.of(9),
  },
  { op: 'set-rows', at: ['a'], key: 'pos', rows: { from: 0, count: 2 }, values: [1, null] },
];
const patch: Patch = { ops, base: '0'.repeat(32), result: 'f'.repeat(32) };
const codecs: Codec[] = [JsonCodec, SexprCodec, MsgPackCodec, cborCodec()];

describe('repr/patch: set-rows as a tree', () => {
  it('lays a set-rows out by its rows, valid in the patch languages', () => {
    const tree = patchToNode(patch);
    expect(tree.children!.map((c) => Object.keys(c.params!).sort())).toEqual([
      ['at', 'count', 'from', 'key', 'values'],
      ['at', 'key', 'rows', 'values'],
      ['at', 'key', 'path', 'rows', 'values', 'where'],
      ['at', 'count', 'from', 'key', 'values'],
    ]);
    expect(validate(AnyPatchLanguage, tree)).toEqual([]);
    expect(validate(patchLanguage(PatchConformanceLanguage), tree)).toEqual([]);
    expect(SexprCodec.encode(patchToNode({ ops: [ops[1]] }))).toContain(':rows (:$column int32');
  });

  it('reads back through every codec', () => {
    expect(patchFromNode(patchToNode(patch))).toEqual({ patch, issues: [] });
    for (const codec of codecs) {
      const decoded = (codec as Codec<string | Uint8Array>).decode(codec.encode(patchToNode(patch)));
      expect(decoded.issues, codec.id).toEqual([]);
      const read = patchFromNode(decoded.node!);
      expect(read.issues, codec.id).toEqual([]);
      expect(read.patch, codec.id).toEqual(patch);
    }
  });

  it('applies the same read back, and its inverse round trips too', () => {
    const root: Node = { kind: 'doc', children: [{ kind: 'box', id: 'a', params: { c: Float32Array.of(1, 2, 3) } }] };
    const p: Patch = {
      ops: [
        { op: 'set-rows', at: ['a'], key: 'c', rows: { rows: Int32Array.of(0, 2) }, values: Float32Array.of(7, 8) },
      ],
    };
    const r = applyPatch(root, p);
    for (const codec of codecs) {
      const read = patchFromNode((codec as Codec<string | Uint8Array>).decode(codec.encode(patchToNode(p))).node!)
        .patch!;
      const again = applyPatch(root, read);
      expect(again.ok && again.revision, codec.id).toBe(r.ok && r.revision);
      const inverse = r.ok ? r.inverse! : { ops: [] };
      const back = patchFromNode((codec as Codec<string | Uint8Array>).decode(codec.encode(patchToNode(inverse))).node!)
        .patch!;
      const undone = r.ok ? applyPatch(r.root, back) : undefined;
      expect(undone?.ok && undone.revision, codec.id).toBe(revisionOf(root));
    }
  });

  it('refuses a malformed one at its path', () => {
    const read = (params: Record<string, unknown>) =>
      patchFromNode({ kind: 'patch', children: [{ kind: 'set-rows', params: params as Node['params'] }] }).issues.map(
        (i) => [i.code, i.path],
      );
    const values = Float32Array.of(1);
    expect(read({ at: '/a', key: 'c', from: 0, values })).toEqual([['repr.patch.op', ['children', 0, 'params']]]);
    expect(read({ at: '/a', key: 'c', from: 0, count: 1, rows: Int32Array.of(0), values })).toEqual([
      ['repr.patch.op', ['children', 0, 'params']],
    ]);
    expect(read({ at: '/a', key: 'c', rows: [0.5], values })).toEqual([['repr.patch.op', ['children', 0, 'params']]]);
    expect(read({ at: '/a', key: 'c', from: 0, count: 1, values: [{}] })).toEqual([
      ['repr.patch.op', ['children', 0, 'params', 'values']],
    ]);
    expect(read({ at: '/a', key: 'c', from: 0, count: 1, values, path: [true] })).toEqual([
      ['repr.patch.op', ['children', 0, 'params', 'path']],
    ]);
    // sparse rows as a plain list of integers are read as an int32 column
    const list = patchFromNode({
      kind: 'patch',
      children: [{ kind: 'set-rows', params: { at: '/a', key: 'c', rows: [1, 3], values } }],
    });
    expect(list.patch?.ops[0]).toEqual({
      op: 'set-rows',
      at: ['a'],
      key: 'c',
      rows: { rows: Int32Array.of(1, 3) },
      values,
    });
  });

  it('follows a rename as a stored patch, its at an address', () => {
    const L = PatchConformanceLanguage;
    const languages = (id: string) => (id === 'pc.patch' ? patchLanguage(L) : undefined);
    const step = patchToNode({
      ops: [{ op: 'set-rows', at: ['a'], key: 'cols', rows: { from: 0, count: 1 }, values: Float32Array.of(1) }],
    });
    const root: Node = {
      kind: 'doc',
      children: [
        { kind: 'box', id: 'a', params: { cols: Float32Array.of(0) } },
        { kind: 'box', id: 's', params: { step } },
      ],
    };
    const r = applyPatch(
      root,
      { ops: [{ op: 'move', at: ['a'], parent: [], place: { last: true }, rename: 'z' }] },
      { language: L, validate: { languages } },
    );
    expect(r.ok).toBe(true);
    const stored = r.ok ? patchFromNode(r.root.children![0].params!.step as Node).patch : undefined;
    expect(stored?.ops[0]).toMatchObject({ op: 'set-rows', at: ['z'] });
  });
});
