/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The codecs' conformance suite (_spec/codecs.md "Codecs"): trees covering the value model, and `checkCodec`, which
// says how a codec breaks the interface's guarantees (codec.ts). Data and a function, no test framework: a codec's
// own test runs it and expects no failure, so a codec outside this package is held to the same suite. The trees are
// normalized by `ConformanceLanguage`, which declares their columns; their columns are short (8 values at most), so a
// printing that elides past a head of 8 keeps them whole.

import { normalize } from '../schema/normalize.js';
import { defineLanguage } from '../schema/check.js';
import { dataFormsOf } from '../schema/language.js';
import {
  address,
  bytes,
  CategoryColumn,
  categoryColumn,
  categoryFromCodes,
  hashNode,
  isColumn,
  isNode,
  type Node,
  OperatorKinds,
  pathToPointer,
  quantity,
  type Remark,
  type RemarkAnchor,
  revisionOf,
  sym,
  type Value,
} from '../tree/index.js';
import { isAtomObject } from '../tree/values.js';
import type { Codec } from './codec.js';

const any = { type: 'any', doc: 'Anything.' } as const;
const column = <C extends string>(of: C) => ({ type: 'column', of, doc: `A ${of} column.` }) as const;

/** The language that declares the conformance trees' columns. */
export const ConformanceLanguage = defineLanguage({
  id: 'conformance',
  version: '1.0.0',
  root: 'doc',
  doc: "The codecs' conformance trees.",
  kinds: {
    doc: {
      doc: 'The root.',
      parents: [],
      params: {
        any,
        slot: { type: 'node', language: 'conformance', doc: 'A slot.' },
        list: { type: 'list', of: { type: 'node', language: 'conformance', doc: 'A slot.' }, doc: 'Slots.' },
      },
    },
    item: {
      doc: 'An item: every column type.',
      parents: ['doc', 'item'],
      params: {
        any,
        i8: column('int8'),
        u8: column('uint8'),
        i16: column('int16'),
        u16: column('uint16'),
        i32: column('int32'),
        u32: column('uint32'),
        u64: column('uint64'),
        f32: column('float32'),
        f64: column('float64'),
        cat: { type: 'column', of: 'category', missing: true, doc: 'A category column.' },
        to: { type: 'ref', doc: 'A ref.' },
        tos: { type: 'list', of: { type: 'ref', doc: 'A ref.' }, doc: 'Refs.' },
        rows: {
          type: 'table',
          columns: {
            start: { type: 'column', of: 'int32', required: true, doc: 'Starts.' },
            score: { type: 'column', of: 'float64', doc: 'Scores.' },
            label: { type: 'list', of: { type: 'string', doc: 'A label.' }, doc: 'Labels.' },
          },
          doc: 'A table.',
        },
      },
    },
    expr: {
      doc: 'A data form.',
      parents: [],
      data: { args: [{ name: 'x', ...any }], rest: true, max: 8 },
      params: { any },
    },
    arg: {
      doc: "A definition's hole: a parameter by name.",
      parents: [],
      data: { args: [{ name: 'name', type: 'string', required: true, doc: 'The parameter.' }] },
    },
  },
});

const atoms: Record<string, Value> = {
  string: 'text',
  empty: '',
  unicode: 'ä α ☃',
  quote: 'a "quoted" \\ line\nbreak\ttab',
  numberLike: '01',
  wordLike: 'true',
  label: '94A',
  slash: 'HBA_HUMAN/1-141',
  path: '/not//an/address',
  address: '/data/p53/(range :from 94 :to 292)',
  zero: 0,
  negZero: -0,
  float: 1.5,
  big: 1e21,
  small: -1e-7,
  nan: Number.NaN,
  inf: Number.POSITIVE_INFINITY,
  negInf: Number.NEGATIVE_INFINITY,
  bigPlain: 1e20,
  bigPower: 2 ** 60,
  negBigPlain: -(2 ** 53),
  bigint: 12345678901234567890n,
  id: 720575940623626001n,
  idNext: 720575940623626002n,
  idFirst: 2n ** 53n,
  negId: -(2n ** 53n),
  negBigint: -7n,
  yes: true,
  no: false,
  nil: null,
};

/** The atom objects, with the names, numbers, units and addresses a spelling might get wrong. */
const atomObjects: Record<string, Value> = {
  sym: sym('cytoplasm'),
  symCurie: sym('GO:0005737'),
  symHex: sym('0x10'),
  symWordLike: sym('true'),
  symNumberLike: sym('1'),
  symSpace: sym('a b'),
  symSlash: sym('94/A'),
  symAddressLike: sym('/a/b'),
  symEmpty: sym(''),
  q: quantity(7.1, 'uM'),
  qExponent: quantity(1e21, 'eV'),
  qBig: quantity(1e20, 'eV'),
  qSlash: quantity(2, 'kT/nm2'),
  qNaN: quantity(Number.NaN, 'uM'),
  qInf: quantity(Number.POSITIVE_INFINITY, 'nm'),
  qNegInf: quantity(Number.NEGATIVE_INFINITY, 'nm'),
  qNegZero: quantity(-0, 'A'),
  qUnitE: quantity(2, 'e5'),
  root: address('/'),
  addr: address('/data/p53'),
  subtree: address('/data/*'),
  form: address('/data/p53/(range :from 94 :to 292)'),
  formAtoms: address('/cell/(chain :id A :q (:$q 2 "kT/nm2") :s (:$sym a))'),
  formRelativeLike: address('/x/(r :p "./a" :q "../b" :s . :t .. :u (:$sym .))'),
  here: address('.'),
  up: address('..'),
  relative: address('../../c/x'),
  relativeSubtree: address('./*'),
  relativeForm: address('./a/(range :from 94 :to 292)'),
  bytes: bytes(new Uint8Array([0, 1, 254, 255])),
  bytesEmpty: bytes(new Uint8Array(0)),
};

/** The conformance trees, normalized. */
export function conformanceTrees(): readonly { readonly name: string; readonly node: Node }[] {
  const trees: { name: string; node: Node }[] = [
    { name: 'the root alone', node: { kind: 'doc' } },
    { name: 'every atom', node: { kind: 'doc', params: { any: atoms } } },
    {
      name: 'lists, records, slots and odd keys',
      node: {
        kind: 'doc',
        params: {
          any: {
            list: [1, 'a', [], [[null]], { k: [true] }],
            record: { nested: { deeper: {} } },
            'p.ALB': 1,
            'a b': 2,
            ä: 3,
          },
          slot: { kind: 'item', params: { any: 'in a slot' } },
          list: [{ kind: 'doc' }, { kind: 'expr', args: [1] }],
        },
      },
    },
    {
      name: 'ids, custom data and extension kinds',
      node: {
        kind: 'doc',
        custom: { note: 'kept', n: [1, 2] },
        children: [
          { kind: 'item', id: 'α.1+b-c_9', custom: { 'ext:color': '#ff0000' } },
          { kind: 'item', id: '0' },
          { kind: 'ext:thing', id: 'e', params: { any: [1, { x: 'y' }] }, children: [{ kind: 'ext:part' }] },
          { kind: 'item' },
        ],
      },
    },
    {
      name: 'dotted namespaces: kinds, extension keys and remark types',
      node: {
        kind: 'doc',
        children: [
          {
            kind: 'item',
            id: 'k',
            params: { any: 1, 'org.tool:key': [1, 'a'] },
            custom: { 'org.tool.v2:color': '#00ff00' },
            remarks: [
              { type: 'org.tool:layout', data: { x: 1 }, at: { key: 'org.tool:key' } },
              { type: 'org.tool.v2:mark', text: 'kept', at: { key: 'org.tool.v2:color', where: 'custom' } },
            ],
          },
          {
            kind: 'org.project:thing',
            id: 't',
            params: { 'org.project:size': 2 },
            children: [{ kind: 'org.project.module:part', id: 'p' }, { kind: 'item' }],
          },
        ],
      },
    },
    {
      name: 'data forms',
      node: {
        kind: 'doc',
        params: {
          slot: { kind: 'expr', args: ['/data/p53', 2, { kind: 'expr', args: [[1, 2]] }], params: { any: 1 } },
        },
      },
    },
    { name: 'operator forms, read with no language', node: operators() },
    {
      name: 'operator forms as children',
      node: { kind: 'doc', children: [{ kind: '>', args: [1, 2] }, { kind: 'item', id: 'a' }, { kind: '?' }] },
    },
    { name: 'an operator form as the root', node: { kind: '?' } },
    {
      name: 'typed columns of every element type',
      node: {
        kind: 'doc',
        children: [
          {
            kind: 'item',
            id: 'columns',
            params: {
              i8: new Int8Array([-128, 0, 127]),
              u8: new Uint8Array([0, 255]),
              i16: new Int16Array([-32768, 32767]),
              u16: new Uint16Array([0, 65535]),
              i32: new Int32Array([-2147483648, 0, 2147483647]),
              u32: new Uint32Array([0, 4294967295]),
              u64: new BigUint64Array([0n, 7n, 2n ** 53n - 1n, 2n ** 53n, 720575940623626001n, 2n ** 64n - 1n]),
              f32: new Float32Array([0.1, Number.NaN, -0, Number.POSITIVE_INFINITY, -1.5e-30]),
              f64: new Float64Array([Number.NaN, -0, 0, Number.NEGATIVE_INFINITY, Math.PI, 1e300, 5e-324]),
              cat: categoryColumn(['b', 'a', null, 'b']),
            },
          },
          {
            kind: 'item',
            id: 'empty',
            params: { i32: new Int32Array(0), f64: new Float64Array(0), cat: categoryColumn([]) },
          },
        ],
      },
    },
    {
      name: 'columns outside declared params: custom data, an any param, a NaN with a payload and a sign bit',
      node: {
        kind: 'doc',
        params: {
          any: {
            c: new Float64Array([1.5, Number.NaN]),
            k: categoryColumn(['x', null, 'y', 'x']),
            l: [new Uint8Array([7])],
          },
        },
        custom: { col: new Int16Array([-3, 3]) },
        children: [
          {
            kind: 'item',
            id: 'nan',
            params: { f32: oddNaN(Float32Array), f64: oddNaN(Float64Array), any: oddNaN(Float32Array) },
            custom: { f64: oddNaN(Float64Array) },
          },
        ],
      },
    },
    {
      name: 'a table with an extra column',
      node: {
        kind: 'doc',
        children: [
          {
            kind: 'item',
            id: 't',
            params: { rows: { start: [0, 10], score: [0.5, null], label: ['x', 'y'], extra: [true, false] } },
          },
        ],
      },
    },
    {
      name: 'the atom objects at every value position',
      node: {
        kind: 'doc',
        params: {
          any: { ...atomObjects, list: Object.values(atomObjects), record: { nested: atomObjects } },
          slot: { kind: 'expr', args: Object.values(atomObjects) },
        },
        custom: atomObjects,
        children: [
          {
            kind: 'item',
            id: 't',
            params: { rows: { start: [0, 1], extra: [sym('a'), bytes(new Uint8Array([1]))] } },
          },
        ],
      },
    },
    {
      name: 'definitions: a def with a hole, a use with arguments and overrides, exposed steps',
      node: {
        kind: 'doc',
        params: {
          any: {
            def: {
              kind: 'def',
              id: 'g',
              params: { params: { s: { type: 'number', min: 0 } } },
              children: [
                {
                  kind: 'item',
                  id: 'b',
                  params: { any: { kind: 'arg', args: ['s'] }, exposes: { tip: address('./c/d') } },
                },
              ],
            },
            use: {
              kind: 'use',
              id: 'u',
              params: {
                def: address('/defs/g'),
                with: { s: 1, t: '/a', h: { kind: 'arg', args: ['s'] } },
                set: {
                  kind: 'patch',
                  children: [
                    { kind: 'set', params: { at: './x/(exposed tip)', key: 'any', value: 2 } },
                    { kind: 'insert', params: { parent: '.', last: true, node: { kind: 'item', id: 'z' } } },
                  ],
                },
              },
            },
            exposed: address('/u/(exposed tip)'),
            exposedRelative: address('./x/(exposed tip)'),
          },
          slot: { kind: 'arg', args: ['s'] },
        },
      },
    },
    { name: 'a deep tree', node: deep(64) },
    { name: 'remarks at every anchor and place', node: remarked() },
    { name: 'one object at a declared and an untyped place', node: shared() },
    { name: 'a column of every element type after content of an odd number of bytes', node: afterOdd() },
  ];
  return trees.map(({ name, node }) => ({ name, node: normalize(ConformanceLanguage, node) }));
}

/**
 * Operator forms (`OperatorKinds`), which no language declares here, so every reader takes them as data forms with no
 * language: each operator; nested; in a param, a list, a record, another form's args, custom data and a slot; one with
 * params and a node arg; empty args (`(?)`); `/` over words and over addresses; numbers a spelling might take for an
 * operator (`-1`, `-0.5`).
 */
function operators(): Node {
  const each: Node[] = [...OperatorKinds].map((kind, i) => ({ kind, args: [{ kind: 'expr', args: ['x'] }, i] }));
  const nested: Node = {
    kind: '->',
    args: [{ kind: '*', args: [2, { kind: '+', args: [1, { kind: '-', args: [-1, -0.5] }] }] }, { kind: '?' }],
  };
  return {
    kind: 'doc',
    params: {
      any: {
        each,
        nested,
        record: { test: { kind: '>', args: [{ kind: 'expr', args: ['b-factor'] }, 60] } },
        divide: { kind: '/', args: ['a', 'b'] },
        addresses: { kind: '/', args: ['/a', '/b'] },
        atoms: { kind: '/', args: [address('/a'), address('/b')] },
        edge: {
          kind: '->',
          args: [
            { kind: 'item', id: 'a', params: { any: 1 } },
            { kind: 'item', id: 'b' },
          ],
          params: { weight: 2, 'org.tool:label': 'e' },
        },
        empty: { kind: '?' },
      },
      slot: { kind: '<=', args: [{ kind: '-', args: [3] }, nested] },
      list: [{ kind: '=', args: [1, 1] }, { kind: 'doc' }, { kind: '?', args: [sym('x')] }],
    },
    custom: { when: { kind: '!=', args: ['a', null] } },
    children: [{ kind: 'item', id: 'p', params: { any: [{ kind: '>=', args: [1, 0] }] } }],
  };
}

const comment = (text: string | undefined, at: RemarkAnchor = 'head'): Remark =>
  text === undefined ? { type: 'comment', at } : { type: 'comment', text, at };

/**
 * Remarks at every anchor (head, tail, a param's key, a custom key, an arg) and place (the root, a child, a child
 * without an id, a slot's node, a data form in args and in a list), with the texts and data a spelling might get
 * wrong: lines, blank lines, a leading space, brackets and `;`; two comments at one anchor, a comment without text,
 * a comment with data, a tool's remark with atom objects and a column; anchors gone (a key unset, an arg past the
 * end), and a data form's arg anchor before an arg that is itself a data form with remarks.
 */
function remarked(): Node {
  const tool: Remark = {
    type: 'ext:layout',
    data: {
      fold: true,
      n: [1, -0, Number.NaN],
      at: address('/a/b'),
      s: sym('x'),
      q: quantity(2, 'nm'),
      c: new Int32Array([1, 2]),
      r: { deep: [{}] },
    },
    at: 'tail',
  };
  const inner: Node = { kind: 'expr', args: [[1, 2]], remarks: [comment('inner form')] };
  return {
    kind: 'doc',
    params: {
      any: 1,
      slot: {
        kind: 'expr',
        args: ['/data/p53', 2, inner],
        params: { any: 1 },
        remarks: [
          comment('slot head'),
          comment('first arg', { arg: 0 }),
          comment('before a form arg', { arg: 2 }),
          comment('gone arg', { arg: 7 }),
          comment('param', { key: 'any' }),
        ],
      },
      list: [
        { kind: 'doc', remarks: [comment('in a list'), { type: 'editor', at: 'head' }] },
        { kind: 'expr', args: [1], remarks: [comment('t', 'tail')] },
      ],
    },
    custom: { note: 'kept' },
    remarks: [
      comment('the root'),
      comment('a second at the head'),
      comment(' lines\n\n  ; (with) "brackets" ä\nend'),
      comment(undefined, { key: 'any' }),
      { type: 'comment', text: 'with data', data: { k: 1 }, at: { key: 'any' } },
      comment('custom', { key: 'note', where: 'custom' }),
      comment('', { key: 'slot' }),
      tool,
      comment('the end', 'tail'),
    ],
    children: [
      {
        kind: 'item',
        id: 'a',
        params: { any: 'x' },
        custom: { c: 1 },
        remarks: [
          comment('child'),
          comment('key', { key: 'any' }),
          comment('gone', { key: 'gone' }),
          comment('ck', { key: 'c', where: 'custom' }),
          comment('child tail', 'tail'),
        ],
        children: [{ kind: 'item', id: 'b', remarks: [{ type: 'ext:mark', text: 'only text', at: 'head' }] }],
      },
      { kind: 'item', remarks: [comment('no id')] },
    ],
  };
}

/** NaNs with a payload and with the sign bit set, which must hash and compare as the canonical NaN. */
function oddNaN(type: typeof Float32Array | typeof Float64Array): Float32Array | Float64Array {
  const column = new type(3);
  const view = new DataView(column.buffer);
  if (type === Float32Array) {
    view.setUint32(0, 0x7fc00001, true);
    view.setUint32(4, 0xffc00000, true);
  } else {
    view.setUint32(4, 0x7ff80000, true);
    view.setUint32(0, 1, true);
    view.setUint32(12, 0xfff80000, true);
  }
  column[2] = 1;
  return column;
}

/**
 * A table, a list of refs and a column, each one object held by a declared place and by an untyped one (`any`, custom
 * data): what an expansion sharing one instance among its uses gives (_spec/codecs.md "Codecs", Where a column is
 * plain and where tagged).
 */
function shared(): Node {
  const rows = { start: Int32Array.of(1, 2), score: Float64Array.of(0.5, Number.NaN) };
  const tos = [address('/a'), address('/b/c')];
  const i32 = Int32Array.of(7, 8);
  const to = address('/d');
  return {
    kind: 'doc',
    children: [
      { kind: 'item', params: { rows, tos, i32, to, any: { rows, tos, i32, to, all: [rows, tos] } }, custom: { rows } },
    ],
  };
}

/** A value copied: no object held twice (atom objects are values, a column's elements copied). */
function unshared<T extends Value>(v: T): T {
  if (v === null || typeof v !== 'object' || isAtomObject(v)) return v;
  if (isColumn(v))
    return (v instanceof CategoryColumn ? categoryFromCodes(v.dict, v.codes.slice()) : (v as Int32Array).slice()) as T;
  if (Array.isArray(v)) return v.map(unshared) as unknown as T;
  const out: Record<string, unknown> = {};
  for (const [k, x] of Object.entries(v)) out[k] = x === undefined ? x : unshared(x as Value);
  return out as T;
}

/**
 * A column of every element type, each after a text of an odd number of bytes in a binary spelling (a head and an
 * even length): where an unpadded column would start unaligned.
 */
function afterOdd(): Node {
  return {
    kind: 'doc',
    params: {
      any: [
        'ab',
        Int8Array.of(-1, 1),
        '',
        Uint8Array.of(1, 2, 3),
        'abcd',
        Int16Array.of(-2, 2),
        'ab',
        Uint16Array.of(1, 2, 3),
        '',
        Int32Array.of(-3, 3),
        'abcdef',
        Uint32Array.of(4, 5, 6),
        'abcd',
        BigUint64Array.of(720575940623626001n, 1n),
        'ab',
        Float32Array.of(0.5, -1.5),
        'abcd',
        Float64Array.of(0.25, -2, 1e300),
        '',
        categoryColumn(['x', null, 'y']),
      ],
    },
  };
}

function deep(depth: number): Node {
  let node: Node = { kind: 'item', id: 'leaf', params: { i32: [depth] } };
  for (let i = depth - 1; i >= 0; i--) node = { kind: 'item', id: `n${i}`, children: [node] };
  return { kind: 'doc', children: [node] };
}

/** What `checkCodec` holds a codec to. */
export interface CheckCodecOptions {
  /**
   * Whether the trees come back with their remarks (by revision: both hashes; the default), or by meaning only: for a
   * reader that skips remarks (the S-expression's for people).
   */
  readonly remarks?: boolean;
  /**
   * Whether every typed column (a category's codes among them) decodes as a view of an input that starts aligned to 8
   * (`buffer` its buffer): for a binary codec that writes its columns aligned. Except a float column holding a NaN
   * (copied to make it canonical); none on a big-endian host (swapped).
   */
  readonly views?: boolean;
}

const HostLittleEndian = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1;

/**
 * How a codec breaks the guarantees on the conformance trees (none: it conforms): a decode issue, a tree that does
 * not come back (by revision, after normalization; by meaning hash for a reader that skips remarks), an encoding that
 * is not deterministic.
 */
export function checkCodec<T extends string | Uint8Array>(codec: Codec<T>, options: CheckCodecOptions = {}): string[] {
  const same =
    options.remarks === false
      ? (a: Node, b: Node) => hashNode(a) === hashNode(b)
      : (a: Node, b: Node) => revisionOf(a) === revisionOf(b);
  const failures: string[] = [];
  const dataForms = dataFormsOf([ConformanceLanguage]);
  for (const { name, node } of conformanceTrees()) {
    let encoded: T;
    try {
      encoded = codec.encode(node);
    } catch (e) {
      failures.push(`${name}: encode threw (${String(e)})`);
      continue;
    }
    // an input that starts aligned: a codec may give a view into a larger buffer
    const input =
      options.views && typeof encoded !== 'string' && encoded.byteOffset % 8 ? (encoded.slice() as T) : encoded;
    const decoded = codec.decode(input, { dataForms });
    if (!decoded.node) {
      const why = decoded.issues.map((i) => `${i.code} at ${i.offset ?? pathToPointer(i.path ?? [])}`).join(', ');
      failures.push(`${name}: decode gave issues (${why})`);
      continue;
    }
    if (options.views && HostLittleEndian && typeof input !== 'string')
      for (const at of copiedColumns(decoded.node, input.buffer))
        failures.push(`${name}: the column at ${at} is a copy, not a view of the input`);
    const back = normalize(ConformanceLanguage, decoded.node);
    if (!same(back, node)) failures.push(`${name}: the decoded tree is not the tree`);
    // a reader that skips remarks gives a tree that prints without them: its encoding is checked on the tree
    if (!sameOutput(codec.encode(options.remarks === false ? node : back), encoded))
      failures.push(`${name}: encoding is not deterministic`);
    // plainness by place: the same tree built with no object held twice prints alike
    if (!sameOutput(codec.encode(unshared(node)), encoded))
      failures.push(`${name}: a tree holding one object at two places prints apart from its copy`);
  }
  return failures;
}

/**
 * The pointers of the typed columns in `node` (a category's codes among them) that are not views of `buffer`, but a
 * float column holding a NaN.
 */
function copiedColumns(node: Node, buffer: ArrayBufferLike): string[] {
  const out: string[] = [];
  const path: (string | number)[] = [];
  const at = (key: string | number, v: unknown) => {
    path.push(key);
    visit(v);
    path.pop();
  };
  const visit = (v: unknown): void => {
    if (v === null || typeof v !== 'object' || isAtomObject(v)) return;
    if (isColumn(v)) {
      // a category by its codes
      const nan = (v instanceof Float32Array || v instanceof Float64Array) && v.some(Number.isNaN);
      if (!nan && (v instanceof CategoryColumn ? v.codes : v).buffer !== buffer) out.push(pathToPointer(path));
      return;
    }
    if (Array.isArray(v)) v.forEach((x, i) => at(i, x));
    else if (isNode(v)) {
      for (const key of ['params', 'custom'] as const) if (v[key]) at(key, v[key]);
      if (v.children) at('children', v.children);
      if (v.args) at('args', v.args);
      v.remarks?.forEach((r, i) => {
        if (!r.data) return;
        path.push('remarks', i);
        at('data', r.data);
        path.length -= 2;
      });
    } else for (const [k, x] of Object.entries(v)) at(k, x);
  };
  visit(node);
  return out;
}

function sameOutput(a: string | Uint8Array, b: string | Uint8Array): boolean {
  if (typeof a === 'string' || typeof b === 'string') return a === b;
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}
