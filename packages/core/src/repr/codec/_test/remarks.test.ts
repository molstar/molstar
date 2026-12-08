/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A node's `remarks` key in JSON and MessagePack (_spec/README.md "Codecs"): after `args`, its entries remarks by
// position (`type`, never `kind`), a malformed one `repr.tree.node.shape` at its path.

import { describe, expect, it } from 'vitest';
import { encodeMsgPack } from '../../../data/msgpack/encode.js';
import { fromJson, JsonCodec, printJson } from '../../codecs/json/index.js';
import { MsgPackCodec } from '../../codecs/msgpack/index.js';
import { parseSexpr } from '../../codecs/sexpr/index.js';
import { patchFromNode } from '../../patch.js';
import { type Node, quantity, revisionOf } from '../../tree/index.js';

const n: Node = {
  kind: 'doc',
  remarks: [
    { type: 'comment', text: 'a', at: 'head' },
    { type: 'ext:layout', data: { q: quantity(2, 'nm'), n: Number.NaN }, at: { key: 'k', where: 'custom' } },
    { type: 'comment', at: { arg: 0 } },
  ],
};

describe('repr/codec: remarks in JSON and MessagePack', () => {
  it('writes them after the other keys, as written, their data tagged', () => {
    expect(printJson({ ...n, children: [{ kind: 'item' }] })).toBe(
      '{"kind":"doc","children":[{"kind":"item"}],"remarks":[{"type":"comment","text":"a","at":"head"},' +
        '{"type":"ext:layout","data":{"q":{"$q":[2,"nm"]},"n":{"$number":"NaN"}},"at":{"key":"k","where":"custom"}},' +
        '{"type":"comment","at":{"arg":0}}]}',
    );
    for (const codec of [JsonCodec, MsgPackCodec] as const) {
      const back = (codec.decode as (x: unknown) => { node?: Node })(codec.encode(n)).node!;
      expect(revisionOf(back)).toBe(revisionOf(n));
      expect(back.remarks).toEqual(n.remarks);
    }
  });

  it('refuses a malformed remark at its path: never a node, a type a word, an anchor of four shapes', () => {
    const cases: [unknown, (string | number)[]][] = [
      [{ kind: 'note', at: 'head' }, ['remarks', 0]],
      [{ type: 'Bad', at: 'head' }, ['remarks', 0, 'type']],
      [{ type: 'comment', text: 1, at: 'head' }, ['remarks', 0, 'text']],
      [{ type: 'comment', data: [1], at: 'head' }, ['remarks', 0, 'data']],
      [{ type: 'comment', at: 'middle' }, ['remarks', 0, 'at']],
      [{ type: 'comment', at: { arg: 1.5 } }, ['remarks', 0, 'at']],
      [{ type: 'comment', at: 'head', other: 1 }, ['remarks', 0, 'other']],
    ];
    for (const [remark, path] of cases) {
      const json = fromJson({ kind: 'doc', remarks: [remark] });
      expect(
        json.issues.map((i) => [i.code, i.path]),
        JSON.stringify(remark),
      ).toEqual([['repr.tree.node.shape', path]]);
      const msgpack = MsgPackCodec.decode(encodeMsgPack({ kind: 'doc', remarks: [remark] }));
      expect(msgpack.issues.map((i) => [i.code, i.path])).toEqual([['repr.tree.node.shape', path]]);
    }
    expect(fromJson({ kind: 'doc', remarks: {} }).issues.map((i) => i.path)).toEqual([['remarks']]);
    // a reserved key in a remark's data, as in a record
    expect(fromJson({ kind: 'doc', remarks: [{ type: 'x', data: { $k: 1 }, at: 'head' }] }).issues[0].code).toBe(
      'repr.tree.value.reserved_key',
    );
  });

  it('reads an anchor in its one spelling: `where: params` is the default, dropped', () => {
    const json = '{"kind":"doc","params":{"k":1},"remarks":[{"type":"comment","at":{"key":"k","where":"params"}}]}';
    const read = JsonCodec.decode(json).node!;
    expect(read.remarks![0].at).toEqual({ key: 'k' });
    expect(printJson(read)).toBe(json.replace(',"where":"params"', ''));
    const sexpr = parseSexpr('(doc (@x :$at (:key "k" :where "params")))', { remarks: true }).node!;
    expect(sexpr.remarks![0].at).toEqual({ key: 'k' });
    const stored = patchFromNode({
      kind: 'patch',
      children: [{ kind: 'remark', params: { at: '/', remarks: [{ type: 'x', at: { key: 'k', where: 'params' } }] } }],
    });
    expect(stored.patch!.ops[0]).toEqual({ op: 'remark', at: [], remarks: [{ type: 'x', at: { key: 'k' } }] });
  });
});
