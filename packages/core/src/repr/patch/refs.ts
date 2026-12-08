/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ref's value (_spec/README.md "Patches", Refs): what a ref names is the node at its id run, the leading ids of its
// address. Here are its text, the site key that places it in its node, its runs parsed once, and its rewrite when an
// address prefix moves. Finding refs in a tree is ref-pass.ts; the ref index is ref-index.ts.

import {
  type Address,
  type AddressAtom,
  type AddressPattern,
  address,
  isNode,
  type Node,
  parseAddress,
  printAddress,
  type Segment,
  type TreePath,
  type Value,
} from '../tree/index.js';
import type { Where } from './patch.js';
import { isUnder } from './paths.js';
import { siteKeyOf } from './work.js';

/** A ref's value: an address atom (a ref anywhere), or an address string in a slot a language types `ref`. */
export type RefValue = string | AddressAtom;

/** A ref's text: the string, or the atom's canonical printing. */
export const refText = (v: RefValue): string => (typeof v === 'string' ? v : v.text);

/**
 * Where in its node a ref is, as one key: a param's own key, custom data's and a data form's args' marked apart (`rel`
 * is `['params', key, …]`, `['custom', key, …]` or `['args', i, …]`). What an op sets or unsets, and what a rewrite
 * writes, is one such key.
 */
export function siteKey(rel: TreePath): string {
  return siteKeyOf(rel[0] as Where | 'args', rel[1]);
}

/** A site key read back: where it is in its node and its key there (an arg's index for `args`). */
export function keyOfSite(key: string): { readonly where: Where | 'args'; readonly key: string } {
  const i = key.indexOf('\u0000');
  return i < 0 ? { where: 'params', key } : { where: key.slice(0, i) as Where | 'args', key: key.slice(i + 1) };
}

/** The leading ids of an address, then those of the addresses nested in its forms' values. */
function runsOf(pattern: AddressPattern): Address[] {
  const run: string[] = [];
  for (const s of pattern.segments) {
    if (typeof s !== 'string') break;
    run.push(s);
  }
  const out: Address[] = [run];
  const nested = (v: Value | undefined) => {
    if (typeof v === 'string' && v.startsWith('/')) {
      const p = parseAddress(v).pattern;
      if (p) out.push(...runsOf(p));
    } else if (Array.isArray(v)) v.forEach(nested);
    else if (isNode(v)) for (const k of Object.keys(v.params ?? {})) nested(v.params![k]);
  };
  for (const s of pattern.segments)
    if (typeof s !== 'string') for (const k of Object.keys(s.params ?? {})) nested(s.params![k]);
  return out;
}

/**
 * A ref with `from` (an address prefix) moved to `to`: its id run if `from` is a prefix of it, and the addresses
 * nested in its forms the same way (they are part of it, an atom's too). The value unchanged (the same string or atom)
 * when nothing matches, else printed canonically: a string as a string, an atom as an atom.
 */
export function rewriteRef(value: RefValue, from: Address, to: Address): RefValue {
  if (typeof value !== 'string') {
    const text = rewriteText(value.text, from, to);
    return text === value.text ? value : address(text);
  }
  return rewriteText(value, from, to);
}

function rewriteText(value: string, from: Address, to: Address): string {
  if (from.length && !value.includes(from[0])) return value;
  const pattern = parseAddress(value).pattern;
  if (!pattern) return value;
  let changed = false;
  const nested = (v: Value | undefined): Value | undefined => {
    if (typeof v === 'string' && v.startsWith('/')) {
      const w = rewriteText(v, from, to);
      if (w !== v) changed = true;
      return w;
    }
    if (Array.isArray(v)) {
      const out = v.map(nested) as Value[];
      return out.some((x, i) => x !== v[i]) ? out : v;
    }
    if (isNode(v)) return form(v);
    return v;
  };
  const form = (f: Node): Node => {
    if (!f.params) return f;
    let params: Record<string, Value> | undefined;
    for (const k of Object.keys(f.params)) {
      const w = nested(f.params[k]);
      if (w !== f.params[k]) (params ??= { ...f.params })[k] = w as Value;
    }
    return params ? { ...f, params } : f;
  };
  let segments: Segment[] = [...pattern.segments];
  let run = 0;
  while (run < segments.length && typeof segments[run] === 'string') run++;
  if (run >= from.length && isUnder(segments.slice(0, run) as Address, from)) {
    segments = [...to, ...segments.slice(from.length)];
    changed = true;
  }
  segments = segments.map((s) => (typeof s === 'string' ? s : form(s)));
  return changed ? printAddress(segments, pattern.subtree) : value;
}

/** A ref's runs, parsed once per text (most refs of a spec repeat a few texts); undefined when it is no address. */
const Parsed = new Map<string, readonly Address[] | null>();
/** An atom's runs, read once per atom from its pattern (an atom is always an address). */
const AtomRuns = new WeakMap<AddressAtom, readonly Address[]>();
export function parsedRuns(value: RefValue): readonly Address[] | undefined {
  // a relative ref's runs are its holder's to give: never read from the root
  if (typeof value !== 'string' && value.pattern.up !== undefined) return undefined;
  if (typeof value !== 'string') {
    let r = AtomRuns.get(value);
    if (!r) AtomRuns.set(value, (r = runsOf(value.pattern)));
    return r;
  }
  let runs = Parsed.get(value);
  if (runs === undefined) {
    const pattern = parseAddress(value).pattern;
    runs = pattern ? runsOf(pattern) : null;
    if (Parsed.size > 50_000) Parsed.clear();
    Parsed.set(value, runs);
  }
  return runs ?? undefined;
}
