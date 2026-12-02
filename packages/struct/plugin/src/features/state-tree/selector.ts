/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Node selectors (plugin › Tools › State tree): CSS-like selectors over the state tree's nodes. A list is comma
// separated; a compound chains simple selectors by a space (any ancestor) or `>` (the parent, decorators looked
// through: a decorator between a node and its parent is not a level). A simple selector is a kind (`structure`,
// `representation`, `cell` for plumbing, `*`), `#ref`, `[name op value]` (names `label`, `transformer`, `ref`, `kind`,
// `tag`; ops `=` equal, `*=` contains, `^=` starts, `$=` ends, these three ignoring case; the value bare or quoted) and the pseudo classes
// `:hidden`, `:visible`, `:failed`, `:decorator`.

import { codedError } from '../../reporting/errors.js';

export interface SelectableNode {
  readonly ref: string;
  readonly parent: string | undefined;
  readonly kind: string;
  readonly label: string;
  readonly transformer: string;
  readonly tags: readonly string[];
  readonly hidden: boolean;
  readonly failed: boolean;
  readonly decorator: boolean;
}

type Op = '=' | '*=' | '^=' | '$=';
interface Simple {
  kind?: string;
  attrs: { name: string; op: Op; value: string }[];
  pseudos: string[];
}
type Compound = { simple: Simple; via: 'descendant' | 'child' }[];

const Names = new Set(['label', 'transformer', 'ref', 'kind', 'tag']);
const Pseudos = new Set(['hidden', 'visible', 'failed', 'decorator']);
const Word = /[A-Za-z0-9_-]/;

function bad(text: string, at: number, message: string): never {
  throw codedError('struct.state.bad-selector', `Selector '${text}': ${message} at ${at}`, undefined, undefined, {
    selector: text,
    at,
  });
}

/** The selector as compounds (a list); a malformed one is `struct.state.bad-selector` naming where. */
export function parseSelector(text: string): Compound[] {
  const list: Compound[] = [];
  let i = 0;
  const n = text.length;
  const spaces = () => {
    const from = i;
    while (i < n && /\s/.test(text[i])) i++;
    return i > from;
  };
  const word = () => {
    const from = i;
    while (i < n && Word.test(text[i])) i++;
    return text.slice(from, i);
  };
  const value = () => {
    const q = text[i];
    if (q === '"' || q === "'") {
      const end = text.indexOf(q, i + 1);
      if (end < 0) bad(text, i, 'a quote is not closed');
      const v = text.slice(i + 1, end);
      i = end + 1;
      return v;
    }
    const from = i;
    while (i < n && text[i] !== ']') i++;
    return text.slice(from, i).trim();
  };
  const simple = (): Simple => {
    const s: Simple = { attrs: [], pseudos: [] };
    const start = i;
    if (text[i] === '*') i++;
    else if (/[A-Za-z]/.test(text[i] ?? '')) s.kind = word();
    for (;;) {
      const c = text[i];
      if (c === '#') {
        i++;
        const ref = word();
        if (!ref) bad(text, i, 'a ref is missing after #');
        s.attrs.push({ name: 'ref', op: '=', value: ref });
      } else if (c === '[') {
        i++;
        const name = word();
        if (!Names.has(name)) bad(text, i, `no attribute '${name}' (${[...Names].join(', ')})`);
        const op = (['*=', '^=', '$=', '='] as const).find((o) => text.startsWith(o, i));
        if (!op) bad(text, i, 'an operator (=, *=, ^=, $=) is missing');
        i += op.length;
        const v = value();
        if (text[i] !== ']') bad(text, i, "']' is missing");
        i++;
        s.attrs.push({ name, op, value: v });
      } else if (c === ':') {
        i++;
        const p = word();
        if (!Pseudos.has(p)) bad(text, i, `no pseudo class '${p}' (${[...Pseudos].join(', ')})`);
        s.pseudos.push(p);
      } else break;
    }
    if (i === start) bad(text, i, 'a selector is expected');
    return s;
  };
  for (;;) {
    spaces();
    const compound: Compound = [{ simple: simple(), via: 'descendant' }];
    for (;;) {
      const gap = spaces();
      if (i >= n || text[i] === ',') break;
      let via: 'descendant' | 'child' = 'descendant';
      if (text[i] === '>') {
        via = 'child';
        i++;
        spaces();
      } else if (!gap) bad(text, i, 'a space, > or , is expected');
      compound.push({ simple: simple(), via });
    }
    list.push(compound);
    if (i >= n) break;
    i++;
  }
  return list;
}

/** `=` is exact; the others ignore case (a label is found as it is typed). */
const test = (op: Op, have: string, want: string) => {
  if (op === '=') return have === want;
  const h = have.toLowerCase();
  const w = want.toLowerCase();
  return op === '*=' ? h.includes(w) : op === '^=' ? h.startsWith(w) : h.endsWith(w);
};

function matchesSimple(s: Simple, node: SelectableNode): boolean {
  if (s.kind !== undefined && node.kind !== s.kind) return false;
  for (const a of s.attrs) {
    const have =
      a.name === 'tag'
        ? node.tags.some((t) => test(a.op, t, a.value))
        : test(a.op, String((node as never)[a.name]), a.value);
    if (!have) return false;
  }
  for (const p of s.pseudos) {
    if (p === 'hidden' && !node.hidden) return false;
    if (p === 'visible' && node.hidden) return false;
    if (p === 'failed' && !node.failed) return false;
    if (p === 'decorator' && !node.decorator) return false;
  }
  return true;
}

/** The nodes `selector` matches, in the order given (a tree's pre-order). */
export function selectNodes(selector: string, nodes: readonly SelectableNode[]): SelectableNode[] {
  const compounds = parseSelector(selector);
  const byRef = new Map(nodes.map((n) => [n.ref, n]));
  const parentOf = (n: SelectableNode) => (n.parent !== undefined ? byRef.get(n.parent) : undefined);
  /** The nearest ancestor that is a level: decorators are looked through. */
  const levelParent = (n: SelectableNode) => {
    let p = parentOf(n);
    while (p?.decorator) p = parentOf(p);
    return p;
  };
  // `compound[k]` matches `n`, its earlier parts matching `n`'s ancestors
  const matches = (compound: Compound, k: number, n: SelectableNode): boolean => {
    if (!matchesSimple(compound[k].simple, n)) return false;
    if (k === 0) return true;
    if (compound[k].via === 'child') {
      const p = levelParent(n);
      return !!p && matches(compound, k - 1, p);
    }
    for (let p = parentOf(n); p; p = parentOf(p)) if (matches(compound, k - 1, p)) return true;
    return false;
  };
  return nodes.filter((n) => compounds.some((c) => matches(c, c.length - 1, n)));
}
