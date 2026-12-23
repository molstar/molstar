/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ops' shapes (_spec/schema.md "Definitions", The instance skeleton): the eight ops of a patch and the patch
// language's kinds as data, declared here and re-exported by `repr/patch`, which applies them, so the instance
// skeleton (a definition's body with its uses' overrides dry-run over ids) reads an override with no import of `patch`.
// The override patch language (`<language id>.override`) is described here too: a stored patch whose `at` and `parent`
// are relative to an instance's root; `checkLanguage` checks a use's `set` slot by its id, and validation resolves it
// with no registration.

import {
  type Address,
  type AddressPattern,
  type Column,
  isNode,
  isSym,
  type Node,
  own,
  parseAddress,
  type Remark,
  type TreePath,
  type Value,
} from '../tree/index.js';
import type { RowSet, Where } from './changes.js';
import type { Fields, KindSpec, Language, ParamType } from './language.js';

/**
 * Where a node goes among its new siblings: after one (by id), first (`after: null`), last, or at an index (`0` to the
 * count of the siblings, the node itself not counted): the one form under a parent holding a child with no id.
 */
export type Place = { readonly after: string | null } | { readonly last: true } | { readonly index: number };

export interface SetOp {
  readonly op: 'set';
  readonly at: Address;
  readonly key: string;
  readonly value: Value;
  readonly where?: Where;
}
export interface UnsetOp {
  readonly op: 'unset';
  readonly at: Address;
  readonly key: string;
  readonly where?: Where;
}
export interface InsertOp {
  readonly op: 'insert';
  readonly parent: Address;
  readonly place: Place;
  readonly node: Node;
}
/** Removes the node at `at`; with `child`, `at` is its parent and the node its child at that index (an id or none). */
export interface RemoveOp {
  readonly op: 'remove';
  readonly at: Address;
  readonly child?: number;
}
/**
 * Moves the node at `at` (with `child`, `at` its parent and the node its child at that index) to a parent and a place,
 * renamed with `rename` (never a node with no id: no op takes an id away).
 */
export interface MoveOp {
  readonly op: 'move';
  readonly at: Address;
  readonly child?: number;
  readonly parent: Address;
  readonly place: Place;
  readonly rename?: string;
}
export interface ReplaceOp {
  readonly op: 'replace';
  readonly at: Address;
  readonly node: Node;
}
/**
 * Sets the remark list of the node at `at` whole, or with `path` of a node inside one of its values (`['params', 'q']`,
 * `['args', 0]`, deeper through lists, records and a node's `params`, `custom`, `args` and `children`). An empty list
 * takes them all. Changes nothing a holder computes from (the meaning hash).
 */
export interface RemarkOp {
  readonly op: 'remark';
  readonly at: Address;
  readonly path?: TreePath;
  readonly remarks: readonly Remark[];
}
/**
 * Writes `values` at `rows` of the column at `key` (with `path`, of a column inside the key's value: a table's or a
 * record's), one value a row in the rows' order, of the column's element type; its length never changes (a length
 * change is a `set` of the whole column). With a language, a plain list of values is typed by the column's declaration.
 */
export interface SetRowsOp {
  readonly op: 'set-rows';
  readonly at: Address;
  readonly key: string;
  readonly where?: Where;
  /** Inside the key's value, to a column of a table or a record: `['x']`; absent, the value is the column. */
  readonly path?: readonly (string | number)[];
  /** Dense or sparse, all within the column. */
  readonly rows: RowSet;
  /** One value a row, in the rows' order: a column of the column's element type (or, with a language, a plain list). */
  readonly values: Column | readonly (number | bigint | string | null)[];
}
export type Op = SetOp | UnsetOp | InsertOp | RemoveOp | MoveOp | ReplaceOp | RemarkOp | SetRowsOp;

/** The ops' kinds in a patch tree. */
export const OpKinds: readonly Op['op'][] = [
  'set',
  'unset',
  'insert',
  'remove',
  'move',
  'replace',
  'remark',
  'set-rows',
];

const Revision = { type: 'string', pattern: '^[0-9a-f]{32}$' } as const;
const Where = {
  type: 'string',
  enum: ['params', 'custom'],
  doc: 'Whether the key is a param (the default) or custom data.',
} as const;
const PlaceFields = {
  after: { type: 'string', doc: 'The id of the sibling it goes after.' },
  first: { type: 'boolean', doc: 'It goes first among its siblings.' },
  last: { type: 'boolean', doc: 'It goes last among its siblings.' },
  index: { type: 'integer', min: 0, doc: 'The index it takes among its siblings, from 0.' },
} as const;
const Child = {
  type: 'integer',
  min: 0,
  doc: 'With it, `at` is the parent and the op takes its child at this index, from 0.',
} as const;

/**
 * The patch language's kinds as data: `patch` and one kind an op, embedded nodes of type `node` (a slot of the target
 * language, or `any`). With `override`, `at` and `parent` are relative to an instance's root and a patch has no
 * `base` or `result`.
 */
export function patchKinds(node: ParamType, override = false): Record<string, KindSpec> {
  const from = override ? "relative to the instance's root (./a, ./(exposed n))" : 'ids only';
  const At = { type: 'string', required: true, doc: `The address of the node the op changes (${from}).` } as const;
  const Parent = { type: 'string', required: true, doc: `The address of the new parent (${from}).` } as const;
  const Key = { type: 'string', required: true, doc: 'The key it sets or unsets.' } as const;
  const embedded = { ...node, required: true, doc: 'The node it inserts or replaces with.' } as Fields[string];
  const op = (doc: string, params: Fields): KindSpec => ({ doc, parents: ['patch'], ids: 'forbidden', params });
  return {
    patch: {
      doc: 'A patch: its ops in order.',
      parents: [],
      ids: 'forbidden',
      ...(override
        ? {}
        : {
            params: {
              base: { ...Revision, doc: 'The revision it was made against.' },
              result: { ...Revision, doc: 'The revision it gives.' },
            },
          }),
    },
    set: op('Sets one key.', {
      at: At,
      key: Key,
      value: { type: 'any', required: true, doc: 'The value.' },
      where: Where,
    }),
    unset: op('Unsets one key.', { at: At, key: Key, where: Where }),
    insert: op('Inserts a node under a parent, at a place.', { parent: Parent, ...PlaceFields, node: embedded }),
    remove: op('Removes a node and its subtree.', { at: At, child: Child }),
    move: op('Moves a node to a parent and a place, optionally under a new id.', {
      at: At,
      child: Child,
      parent: Parent,
      ...PlaceFields,
      rename: { type: 'string', doc: 'Its id at the new place.' },
    }),
    replace: op('Replaces a whole node, its id kept.', { at: At, node: embedded }),
    remark: op('Sets the remarks of a node, or of a node in one of its values, whole.', {
      at: At,
      path: {
        type: 'any',
        doc: 'Where the node is in its values: params, custom or args, a key or index, then keys and indices.',
      },
      remarks: {
        type: 'any',
        required: true,
        doc: 'The remarks, in order: records of type, text, data and at (head, tail, a key or an arg).',
      },
    }),
    'set-rows': op('Sets some rows of a column, its length kept: a range (from, count) or sorted rows.', {
      at: At,
      key: { ...Key, doc: 'The key whose value is, or holds, the column.' },
      where: Where,
      path: { type: 'any', doc: 'Where the column is inside the value: keys and indices.' },
      from: { type: 'integer', min: 0, doc: 'The first row of a range.' },
      count: { type: 'integer', min: 0, doc: 'How many rows the range has.' },
      rows: { type: 'any', doc: 'The rows, sorted and unique: an int32 column.' },
      values: { type: 'any', required: true, doc: "One value a row, in the rows' order: a column of its type." },
    }),
  };
}

const PatchShapes = new WeakMap<Language, boolean>();

/**
 * Whether a language is a patch language, by its shape (a copy of one is one too): its root `patch`, its kinds `patch`
 * and the ops, each op under `patch` only. A relative ref in its ops' content resolves against the node the op writes,
 * so it has a holder though the content has no address (_spec/README.md "Addresses", Relative addresses).
 */
export function isPatchLanguage(language: Language): boolean {
  let known = PatchShapes.get(language);
  if (known === undefined) {
    const kinds = Object.keys(language.kinds);
    known =
      language.root === 'patch' &&
      kinds.length === OpKinds.length + 1 &&
      own(language.kinds, 'patch') !== undefined &&
      OpKinds.every((k) => {
        const spec = own(language.kinds, k);
        return spec !== undefined && spec.parents.length === 1 && spec.parents[0] === 'patch';
      });
    PatchShapes.set(language, known);
  }
  return known;
}

/** The suffix of an override patch language's id. */
export const OverrideSuffix = '.override';

const Overrides = new WeakMap<Language, Language>();
/** Each override patch language's own language. */
const OverrideOf = new WeakMap<Language, Language>();

/** The language an override patch language overrides (`<language id>.override`), or undefined for any other. */
export const overrideTarget = (o: Language): Language | undefined => OverrideOf.get(o);

/**
 * The override patch language of a language with definitions: memoized, its id `<language id>.override`, its
 * embedded nodes slots of the language. Its kinds are the patch language's (checked by `patchLanguage`'s
 * `defineLanguage`), so it is built without a check here: `schema`'s checker resolves it, and `check` imports the
 * checker.
 */
export function overrideLanguage(language: Language): Language {
  let o = Overrides.get(language);
  if (!o) {
    o = Object.freeze({
      id: `${language.id}${OverrideSuffix}`,
      version: language.version,
      root: 'patch',
      doc: `Overrides of ${language.id}: ops relative to an instance's root, applied in order.`,
      kinds: patchKinds({ type: 'node', language: language.id }, true),
    });
    Overrides.set(language, o);
    OverrideOf.set(o, language);
  }
  return o;
}

/**
 * A slot's language by id, as validation and normalization resolve it: the validated language, a registered one, or
 * the override patch language of either (`<id>.override`), which needs no registration.
 */
export function slotLanguage(
  id: string,
  language: Language | undefined,
  languages: ((id: string) => Language | undefined) | undefined,
): Language | undefined {
  const l = id === language?.id ? language : languages?.(id);
  if (l || !id.endsWith(OverrideSuffix)) return l;
  const baseId = id.slice(0, -OverrideSuffix.length);
  const base = baseId === language?.id ? language : languages?.(baseId);
  return base?.definitions ? overrideLanguage(base) : undefined;
}

/** The name a form takes (`(<exposed> tip)`): its one positional, a string or a symbol, or undefined. */
export function nameOf(form: Node): string | undefined {
  const a = form.args;
  if (!a || a.length !== 1) return undefined;
  const v = a[0];
  return typeof v === 'string' ? v : isSym(v) ? v.name : undefined;
}

/**
 * An override's address read for its form (_spec/definitions.md "The surface"): from the instance's root (`.`,
 * `./a/b`), its ids then at most one exposed step, last; or why it names no node an override may (`repr.patch.op` at
 * apply, as validation says it). The one reader: the skeleton's dry run and the override patch work read it so.
 */
export function overrideForm(
  exposedKind: string,
  p: AddressPattern,
): { readonly ids: Address; readonly exposed?: string } | { readonly malformed: string } {
  if (p.up === undefined) return { malformed: "An override names its nodes from the instance's root (./a)" };
  if (p.up > 0) return { malformed: 'An override stays inside its instance' };
  if (p.subtree) return { malformed: 'An override names one node' };
  const segs = p.segments;
  for (let i = 0; i < segs.length; i++) {
    const s = segs[i];
    if (typeof s === 'string') continue;
    if (s.kind !== exposedKind) return { malformed: 'An override never targets a form' };
    if (i !== segs.length - 1) return { malformed: 'An exposed step ends an address' };
    const name = nameOf(s);
    if (name === undefined) return { malformed: 'An exposed step names one exposed node' };
    return { ids: segs.slice(0, i) as Address, exposed: name };
  }
  return { ids: segs as Address };
}

/**
 * An op of a patch tree read for its ids only (the instance skeleton's dry run): its addresses as patterns (relative
 * ones kept, an exposed step among their segments), its place, its new id, the node it embeds. Values are not read.
 */
export interface IdOp {
  readonly op: Op['op'];
  /** The op's index among the patch's children. */
  readonly index: number;
  readonly at?: AddressPattern;
  /** With it, `at` is the parent and the op takes its child at this index. */
  readonly child?: number;
  readonly parent?: AddressPattern;
  readonly place?: Place;
  readonly rename?: string;
  readonly node?: Node;
}

/** An index among children: an integer from 0. */
const isIndex = (v: unknown): v is number => Number.isSafeInteger(v) && (v as number) >= 0;

/**
 * A patch tree's ops, for their ids only: each op the reader can place (its addresses parse, relative ones too; its
 * place is one of after, first, last and index; a `child` an index), as the patch work reads them. An op it cannot read
 * is left out: what is wrong with it is validation's and `patchFromNode`'s to say.
 */
export function readIdOps(patch: Node): IdOp[] {
  const out: IdOp[] = [];
  if (!isNode(patch) || !patch.children) return out;
  patch.children.forEach((c, index) => {
    if (!OpKinds.includes(c.kind as Op['op'])) return;
    const params = c.params ?? {};
    const pattern = (k: string): AddressPattern | undefined | null => {
      const v = own(params, k);
      if (v === undefined) return undefined;
      const text = typeof v === 'string' ? v : String(v);
      return parseAddress(text, { relative: true }).pattern ?? null;
    };
    const at = pattern('at');
    const parent = pattern('parent');
    if (at === null || parent === null) return;
    const op = c.kind as Op['op'];
    const needsParent = op === 'insert' || op === 'move';
    if ((op !== 'insert' && !at) || (needsParent && !parent)) return;
    const child = op === 'remove' || op === 'move' ? own(params, 'child') : undefined;
    if (child !== undefined && !isIndex(child)) return;
    let place: Place | undefined;
    if (needsParent) {
      const after = own(params, 'after');
      const first = own(params, 'first') === true;
      const last = own(params, 'last') === true;
      const index = own(params, 'index');
      if ((after !== undefined ? 1 : 0) + (first ? 1 : 0) + (last ? 1 : 0) + (index !== undefined ? 1 : 0) !== 1)
        return;
      if (after !== undefined && typeof after !== 'string') return;
      if (index !== undefined && !isIndex(index)) return;
      place = index !== undefined ? { index } : last ? { last: true } : { after: first ? null : (after as string) };
    }
    const rename = own(params, 'rename');
    const node = own(params, 'node');
    out.push({
      op,
      index,
      ...(at ? { at } : {}),
      ...(child !== undefined ? { child } : {}),
      ...(parent ? { parent } : {}),
      ...(place ? { place } : {}),
      ...(typeof rename === 'string' ? { rename } : {}),
      ...(isNode(node) ? { node } : {}),
    });
  });
  return out;
}
