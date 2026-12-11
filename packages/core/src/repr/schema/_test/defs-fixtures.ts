/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A small language with definitions, for the definitions' tests: a container of defs, groups and leaves (kinds a body
// root may be), typed slots a hole can sit in, and a slot of groups (a kind-typed slot a use may fill); the same with a
// record kind, its records written as nodes.

import { type Value, address, isColumn, isNode, isRecord, type Node } from '../../tree/index.js';
import { isAtomObject, sym } from '../../tree/values.js';
import { defineLanguage, normalize } from '../index.js';

const any = { type: 'any', doc: 'Anything.' } as const;

export const Lab = defineLanguage({
  id: 'lab',
  version: '0.0.0',
  root: 'doc',
  doc: 'A language with definitions.',
  kinds: {
    doc: { doc: 'The root.', parents: [], params: { any } },
    defs: { doc: 'Where definitions live.', parents: ['doc'], ids: 'required' },
    def: {
      doc: 'A definition.',
      parents: ['defs', 'group'],
      ids: 'required',
      params: { params: { type: 'map', of: any, doc: 'Its parameters.' } },
    },
    use: {
      doc: 'A use.',
      parents: [],
      params: {
        def: { type: 'ref', required: true, doc: 'The definition.' },
        with: { type: 'map', of: any, doc: 'The arguments.' },
        set: { type: 'node', language: 'lab.override', doc: 'The overrides.' },
      },
    },
    group: {
      doc: 'A group.',
      parents: ['doc', 'group'],
      ids: 'required',
      params: {
        color: { type: 'string', doc: 'A color.' },
        size: { type: 'number', min: 0, doc: 'A size.' },
        count: { type: 'integer', doc: 'A count.' },
        tags: { type: 'list', of: { type: 'string', doc: 'A tag.' }, doc: 'Tags.' },
        target: { type: 'ref', doc: 'A ref.' },
        look: { type: 'node', language: 'lab', kinds: ['group'], doc: 'A slot of groups.' },
        any,
      },
    },
    leaf: {
      doc: 'A leaf.',
      parents: ['group'],
      ids: 'required',
      params: {
        radius: { type: 'number', min: 0, required: true, doc: 'A radius.' },
        label: { type: 'string', doc: 'A label.' },
      },
    },
    arg: {
      doc: 'A hole: a parameter by name.',
      parents: [],
      data: { args: [{ name: 'name', type: 'string', required: true, doc: 'The parameter.' }] },
    },
  },
  definitions: {
    def: 'def',
    use: 'use',
    param: 'arg',
    exposed: 'exposed',
    keys: { parameters: 'params', exposes: 'exposes', def: 'def', with: 'with', set: 'set' },
  },
});

const recordNodes = (doc: string) => ({ type: 'node', language: 'lab', kinds: ['fields'], doc }) as const;

/**
 * Lab with a record kind, `fields`: a node of it at `params`, `with` and `exposes` is read as the record of its params.
 * Its def's `params` and its use's `with` are declared `any`, so both spellings are admitted.
 */
export const RecLab = defineLanguage({
  ...Lab,
  kinds: {
    ...Lab.kinds,
    def: { ...Lab.kinds.def, params: { params: { ...any, doc: 'Its parameters.' } } },
    use: { ...Lab.kinds.use, params: { ...Lab.kinds.use.params, with: { ...any, doc: 'The arguments.' } } },
    fields: { doc: 'A record, written as a node.', parents: [], ids: 'forbidden' },
  },
  definitions: { ...Lab.definitions, recordKind: 'fields' },
});

/** RecLab writing its records as nodes only: `params` and `with` are node slots of the record kind. */
export const NodeLab = defineLanguage({
  ...RecLab,
  kinds: {
    ...RecLab.kinds,
    def: { ...RecLab.kinds.def, params: { params: recordNodes('Its parameters.') } },
    use: { ...RecLab.kinds.use, params: { ...RecLab.kinds.use.params, with: recordNodes('The arguments.') } },
  },
});

/** A record written as a node of the record kind. */
export const fields = (params: Record<string, Value>): Node => ({ kind: 'fields', params });

/** A node. */
export const n = (kind: string, id?: string, params?: Record<string, Value>, ...children: Node[]): Node => ({
  kind,
  ...(id !== undefined ? { id } : {}),
  ...(params ? { params } : {}),
  ...(children.length ? { children } : {}),
});

/** A hole. */
export const hole = (name: string): Node => ({ kind: 'arg', args: [name] });

/** A use of `/defs/<def>`. */
export const use = (id: string | undefined, def: string, extra: Record<string, Value> = {}): Node =>
  n('use', id, { def: address(def.startsWith('/') || def.startsWith('.') ? def : `/defs/${def}`), ...extra });

/** An override: a patch of ops as nodes, `at` and `parent` relative to the instance. */
export const set = (...ops: Node[]): Node => ({ kind: 'patch', children: ops });

/** A document of defs and the rest. */
export const doc = (defs: readonly Node[], ...rest: Node[]): Node =>
  n('doc', undefined, undefined, n('defs', 'defs', undefined, ...defs), ...rest);

/** A pair of node slots: a doubled argument normalized in them at every place it lands. */
export const Pairs = defineLanguage({
  ...Lab,
  kinds: {
    ...Lab.kinds,
    pair: {
      doc: 'Two slots.',
      parents: ['group'],
      params: {
        a: { type: 'node', language: 'lab', kinds: ['pair', 'tag'], doc: 'One.' },
        b: { type: 'node', language: 'lab', kinds: ['pair', 'tag'], doc: 'Two.' },
      },
    },
    tag: { doc: 'A tag.', parents: [], params: { s: { type: 'string', doc: 'Its text.' } } },
  },
});

/** `k` defs, each passing a pair of its argument to the one before; d0 places it in a pair's two slots. */
export function pairs(k: number): Node {
  const P = { x: { type: 'any' } };
  const defs: Node[] = [n('def', 'd0', { params: P }, n('pair', 'r', { a: hole('x'), b: hole('x') }))];
  for (let i = 1; i <= k; i++)
    defs.push(
      n(
        'def',
        `d${i}`,
        { params: P },
        n(
          'group',
          'r',
          undefined,
          use('a', `d${i - 1}`, { with: { x: n('pair', undefined, { a: hole('x'), b: hole('x') }) } }),
        ),
      ),
    );
  const x = n('tag', undefined, { s: sym('q') });
  return normalize(Pairs, doc(defs, n('group', 'host', undefined, use('u', `d${k}`, { with: { x } }))));
}

/**
 * A tree of Lab or RecLab spelled with the record kind: every record at a def's `params`, a use's `with` and a body
 * root's `exposes` written as a node of it, and a parameter's type at its record positions too (a default as written,
 * the nodes in it spelled alike). Objects held at many places stay shared.
 */
export function spellNodes(root: Node): Node {
  const memo = new Map<object, Value>();
  const map = (r: Record<string, Value>, f: (v: Value) => Value) => {
    const out: Record<string, Value> = {};
    for (const k of Object.keys(r)) if (r[k] !== undefined) out[k] = f(r[k]);
    return out;
  };
  const isRec = (v: Value): v is Record<string, Value> => isRecord(v);
  const type = (t: Value): Value => {
    if (!isRec(t)) return t;
    const out: Record<string, Value> = {};
    for (const k of Object.keys(t)) {
      const x = t[k];
      if (x === undefined) continue;
      if (k === 'default') out[k] = value(x);
      else if (k === 'of') out[k] = Array.isArray(x) ? x.map(type) : type(x);
      else if ((k === 'fields' || k === 'columns') && isRec(x)) out[k] = fields(map(x, type));
      else out[k] = x;
    }
    return fields(out);
  };
  const value = (v: Value): Value => {
    if (v === null || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return v;
    const known = memo.get(v);
    if (known !== undefined) return known;
    let out: Value = v;
    if (Array.isArray(v)) out = v.map(value);
    else if (isRec(v)) out = map(v, value);
    else if (isNode(v)) out = node(v, false);
    memo.set(v, out);
    return out;
  };
  const node = (n: Node, bodyRoot: boolean): Node => {
    const out: { -readonly [K in keyof Node]: Node[K] } = { ...n };
    if (n.params) {
      const p: Record<string, Value> = {};
      for (const k of Object.keys(n.params)) {
        const v = n.params[k];
        if (v === undefined) continue;
        if (n.kind === 'def' && k === 'params' && isRec(v)) p[k] = fields(map(v, type));
        else if (n.kind === 'use' && k === 'with' && isRec(v)) p[k] = fields(map(v, value));
        else if (bodyRoot && k === 'exposes' && isRec(v)) p[k] = fields(map(v, value));
        else p[k] = value(v);
      }
      out.params = p;
    }
    if (n.children) out.children = n.children.map((c) => node(c, n.kind === 'def'));
    return out;
  };
  return node(root, false);
}
