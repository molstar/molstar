/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canonical order of the S-expression printing (_spec/README.md "Codecs", `PrintOptions.order`): a node's params
// in the order its kind declares them, a declared record's fields and a table's columns likewise, the keys nothing
// declares after them (custom data, an `any`, an extension's params, every key without a language) sorted as the hash
// sorts them. Equal trees then print alike whatever order their records were built in.

import type { Fields, Language, ParamType } from '../../schema/index.js';
import { isNode, isRecord, type Node, own, type Value, type ValueRecord } from '../../tree/index.js';

/** A record's keys to print, in order, `undefined` values absent. */
export type KeyOrder = (record: ValueRecord) => string[];

/** A record's keys as it holds them, `undefined` ones absent (as in JSON and the hash). */
export const heldKeys: KeyOrder = (r) => Object.keys(r).filter((k) => r[k] !== undefined);

/** A record's keys sorted as the hash sorts them: the canonical order where nothing is declared. */
export const sortedKeys: KeyOrder = (r) => heldKeys(r).sort();

/** The declared order of `root`'s records by `language` (and the languages its slots name); without one, sorted. */
export function declaredKeys(
  root: Node,
  language?: Language,
  languages?: (id: string) => Language | undefined,
): KeyOrder {
  const declared = language ? declaredOrders(root, language, languages) : undefined;
  return (r) => {
    const held = sortedKeys(r);
    const order = declared?.get(r);
    if (!order) return held;
    const first = order.filter((k) => Object.hasOwn(r, k) && r[k] !== undefined);
    const known = new Set(order);
    return [...first, ...held.filter((k) => !known.has(k))];
  };
}

/** The records of `root` a language declares, each with its fields' declared order. */
function declaredOrders(
  root: Node,
  language: Language,
  languages?: (id: string) => Language | undefined,
): WeakMap<object, readonly string[]> {
  const orders = new WeakMap<object, readonly string[]>();
  const resolve = (id: string) => (id === language.id ? language : languages?.(id));

  function node(lang: Language, n: Node) {
    const spec = own(lang.kinds, n.kind);
    if (n.params) record(spec?.params, n.params);
    const args = spec?.data?.args ?? [];
    if (n.args && args.length) n.args.forEach((v, i) => value(args[Math.min(i, args.length - 1)], v));
    // an extension kind's children are still the language's
    for (const c of n.children ?? []) node(lang, c);
  }

  function record(fields: Fields | undefined, r: ValueRecord) {
    if (!fields) return;
    if (!orders.has(r)) orders.set(r, Object.keys(fields));
    for (const k of Object.keys(r)) {
      const f = own(fields, k);
      const v = r[k];
      if (f && v !== undefined) value(f, v);
    }
  }

  function value(t: ParamType, v: Value) {
    switch (t.type) {
      case 'record':
        if (isRecord(v)) record(t.fields, v);
        return;
      case 'table':
        if (isRecord(v)) record(t.columns, v);
        return;
      case 'list':
        if (Array.isArray(v)) for (const x of v) value(t.of, x);
        return;
      case 'map':
        if (isRecord(v)) for (const k of Object.keys(v)) if (v[k] !== undefined) value(t.of, v[k]);
        return;
      case 'union': {
        const m = t.of.find((x) =>
          isNode(v)
            ? x.type === 'node' && own(resolve(x.language)?.kinds ?? {}, v.kind) !== undefined
            : isRecord(v)
              ? x.type === 'record' || x.type === 'table'
              : Array.isArray(v) && x.type === 'list',
        );
        if (m) value(m, v);
        return;
      }
      case 'node': {
        const lang = isNode(v) ? resolve(t.language) : undefined;
        if (lang) node(lang, v as Node);
        return;
      }
    }
  }

  node(language, root);
  return orders;
}
