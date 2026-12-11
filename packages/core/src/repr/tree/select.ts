/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Addresses resolved, matched and selected (_spec/README.md "Addresses"): the child index, `resolveAddress`,
// `addressOf`, plain child selection (`matchesForm`), `matchesAddress` and bounded selection with the form-resolver
// table. The grammar, its reader and its printing are address.ts's.

import {
  type Address,
  type AddressPattern,
  isExactAddress,
  parseAddress,
  patternIssue,
  type Segment,
} from './address.js';
import { valuesEqual } from './hash.js';
import { hasErrors, type Issue, issueOf, TreeIssues } from './issues.js';
import { isNode, MaxDepth, type Node, own, type Value } from './node.js';
import { isAtomObject } from './values.js';

type Code = keyof typeof TreeIssues.codes;
const issue = (code: Code, message: string, offset?: number, hint?: string): Issue =>
  issueOf(TreeIssues, code, message, { offset, hint });

/** Up to this many children, a lookup by id scans them; past it, it reads the children array's index. */
export const ChildIndexThreshold = 8;

const ChildIndices = new WeakMap<readonly Node[], Map<string, number>>();

/**
 * The position of the first child with `id`, or -1 (_spec/README.md "Addresses", A lookup by id). Above
 * `ChildIndexThreshold` children, a native `Map` from id to position, built on the first lookup and cached per children
 * array: a path copy makes a new array, whose index is built again on its first lookup, O(fan-out) as the copy was.
 */
export function childIndex(children: readonly Node[] | undefined, id: string): number {
  if (!children) return -1;
  if (children.length <= ChildIndexThreshold) {
    for (let i = 0; i < children.length; i++) if (children[i].id === id) return i;
    return -1;
  }
  let index = ChildIndices.get(children);
  if (!index) {
    index = new Map();
    // the first of two siblings with one id, as a scan finds it
    for (let i = children.length - 1; i >= 0; i--) {
      const c = children[i].id;
      if (c !== undefined) index.set(c, i);
    }
    ChildIndices.set(children, index);
  }
  return index.get(id) ?? -1;
}

/** The child with `id` (the first, when two siblings share it), or undefined. */
export function childById(node: Node | undefined, id: string): Node | undefined {
  const i = childIndex(node?.children, id);
  return i < 0 ? undefined : node!.children![i];
}

/** The node at an address, or undefined. */
export function resolveAddress(root: Node, address: Address): Node | undefined {
  let node: Node | undefined = root;
  for (const id of address) {
    node = childById(node, id);
    if (!node) return undefined;
  }
  return node;
}

/** The address of `target` (by identity) in the tree at `root`; undefined if it is not there or has no address. */
export function addressOf(root: Node, target: Node): Address | undefined {
  if (root === target) return [];
  const path: string[] = [];
  const go = (node: Node): boolean => {
    for (const child of node.children ?? []) {
      if (child.id === undefined) continue;
      path.push(child.id);
      if (child === target || go(child)) return true;
      path.pop();
    }
    return false;
  };
  return go(root) ? path : undefined;
}

// ---- matching and selection ----

/**
 * Whether `node` fits the query form (plain child selection): its kind, and for each of the form's params a value of
 * the node's own that is the same atom (`Object.is`: `0` is not `-0`, `nan` is `nan`, `1` is not `1n`, absent is not
 * `nil`), a list param holding that atom, an equal list, or a node fitting the nested form. Params the form does not
 * name, the node's id and its children are not looked at; defaults are not applied.
 */
export function matchesForm(form: Node, node: Node): boolean {
  // positional values are an expression's, never a child's params: such a form selects no child
  if (node.kind !== form.kind || form.args?.length) return false;
  const params = form.params;
  if (!params) return true;
  for (const key in params) {
    if (!Object.hasOwn(params, key)) continue;
    if (!matchesValue(params[key], node.params ? own(node.params, key) : undefined)) return false;
  }
  return true;
}

function matchesValue(want: Value, have: Value | undefined): boolean {
  if (isNode(want)) return isNode(have) && matchesForm(want, have);
  if (Array.isArray(want)) return valuesEqual(want, have);
  // an atom also matches a list param holding it (one scan of the node's own list, which its schema bounds)
  if (Array.isArray(have)) {
    for (const h of have) if (sameAtom(want, h)) return true;
    return false;
  }
  return sameAtom(want, have);
}

/** The same atom: `Object.is`, an atom object by its content (a quantity or an address is not interned). */
const sameAtom = (want: Value, have: Value | undefined) =>
  Object.is(want, have) || (isAtomObject(want) && valuesEqual(want, have));

/**
 * Whether `address` is named by `pattern`: equal to it, or below it when the pattern names a subtree. A pattern test,
 * not existence: id segments compare ids, a form is tested (by child selection) on the node the address names at
 * that depth in `root`. A pattern with forms needs `root`; without it, that is a programmer error (it throws). A
 * pattern given as an object is checked as `parseAddress` checks text; one that is not a pattern matches nothing.
 */
export function matchesAddress(pattern: AddressPattern, address: Address, root?: Node): boolean {
  // an unresolved relative pattern names nothing: it is resolved against its holder first (resolveRelative)
  if (patternIssue(pattern) || pattern.up !== undefined) return false;
  if (!root && !isExactAddress(pattern)) throw new Error('matchesAddress: a pattern with query forms needs the tree');
  const p = pattern.segments;
  if (address.length < p.length || (!pattern.subtree && address.length !== p.length)) return false;
  let node: Node | undefined = root;
  for (let i = 0; i < p.length; i++) {
    const s = p[i];
    if (typeof s === 'string') {
      if (s !== address[i]) return false;
      if (node) node = childById(node, s);
    } else {
      node = childById(node, address[i]);
      if (!node || !matchesForm(s, node)) return false;
    }
  }
  return true;
}

/** A bound: a non-negative integer, or `Infinity` said explicitly (never NaN, a fraction or a negative). */
const isCount = (n: unknown) => n === Number.POSITIVE_INFINITY || (Number.isInteger(n) && (n as number) >= 0);
const refuse = (code: Code, message: string, hint?: string): Selection => ({
  matches: [],
  issues: [issue(code, message, undefined, hint)],
});

/**
 * The first key of a query form, or of a form nested in its values, that its kind's params lack; kinds not in `params`
 * pass.
 */
export function unknownFormKey(form: Node, params: ReadonlyMap<string, ReadonlySet<string>>): string | undefined {
  const values = form.params;
  if (!values) return undefined;
  const known = params.get(form.kind);
  for (const key of Object.keys(values)) {
    if (known && !known.has(key)) return key;
    for (const nested of nestedForms(values[key])) {
      const k = unknownFormKey(nested, params);
      if (k !== undefined) return k;
    }
  }
  return undefined;
}

function nestedForms(v: Value): Node[] {
  if (isNode(v)) return [v];
  if (Array.isArray(v)) return v.flatMap(nestedForms);
  return [];
}

/** Whether the form's kind and every nested form's kind are among `kinds`. */
function knownKinds(form: Node, kinds: ReadonlySet<string>): boolean {
  if (!kinds.has(form.kind)) return false;
  const params = form.params;
  if (params)
    for (const key of Object.keys(params))
      for (const n of nestedForms(params[key])) if (!knownKinds(n, kinds)) return false;
  return true;
}

/**
 * A selected node and its address as segments: ids, or forms where a resolver named the node by one
 * (`/data/genes/(node :key T1)`, a dynamic node that has no id path). Child selection gives ids only.
 */
export interface Selected {
  readonly node: Node;
  readonly address: readonly Segment[];
}

/**
 * What an address, or its prefix, names: nodes, or what a form resolver made of them (`type` is the resolver's: a
 * location, elements; `value` is opaque to the tree).
 */
export type Named =
  | { readonly kind: 'nodes'; readonly matches: readonly Selected[] }
  | { readonly kind: 'other'; readonly type: string; readonly value: unknown };

export interface FormResolverInput {
  /** The form, as read. */
  readonly form: Node;
  /** What the address before the form names (the root, as nodes, for a first segment). */
  readonly prefix: Named;
  readonly root: Node;
  /** The caller's bounds: a result of more nodes or elements than `limit` is the resolver's issue, never a truncation. */
  readonly limit: number;
  readonly maxDepth: number;
  /** The caller's signal and deadline (a `performance.now()` time), for a resolver that walks. */
  readonly signal?: AbortSignal;
  readonly deadline?: number;
}

export interface FormResolverResult {
  readonly result?: Named;
  /** Errors fail the selection; warnings and infos are carried into its issues. */
  readonly issues?: readonly Issue[];
  /**
   * Reserved for evaluation over data read by region: `false` when the result
   * covers only what is loaded, `pending` what is not. Carried into the selection, not acted on yet.
   */
  readonly complete?: boolean;
  readonly pending?: unknown;
}

/**
 * What a form of one kind means: it receives what the prefix names and returns one of its
 * result types, or issues. A result of nodes lets ids, child selection and `/*` follow it.
 */
export type FormResolver = (input: FormResolverInput) => FormResolverResult;

export interface SelectOptions {
  /**
   * At most this many matches, a non-negative integer or an explicit `Infinity` (else `repr.tree.address.option`);
   * more is `repr.tree.address.limit_exceeded` and no matches. It bounds the final matches, not a step's.
   */
  readonly limit: number;
  /**
   * How many levels below the root the walk may go: a count (else `repr.tree.address.option`), at most and by default
   * MaxDepth, so the recursive walk never overflows the stack; deeper is `repr.tree.address.depth_exceeded`.
   */
  readonly maxDepth?: number;
  /** The kinds a form, or a form nested in its values, may name; another is `repr.tree.address.unknown_kind`. */
  readonly kinds?: ReadonlySet<string>;
  /**
   * The params each kind has: a form keyed by a param its kind lacks is `repr.tree.address.unknown_param` (it could
   * match nothing). A kind absent is not checked. Forms with a resolver are the resolver's to check.
   */
  readonly params?: ReadonlyMap<string, ReadonlySet<string>>;
  /**
   * The form-resolver table, by form kind; a form whose kind has none is plain child selection (`matchesForm`), which
   * applies to nodes only.
   */
  readonly resolvers?: Readonly<Record<string, FormResolver>>;
  /** Cancels the walk: read before it and every `CancelEvery` nodes it visits. */
  readonly signal?: AbortSignal;
  /** A `performance.now()` time the walk stops at, read as the signal is. */
  readonly deadline?: number;
}

/** How many nodes a walk visits between two reads of its signal. */
export const CancelEvery = 1024;

export interface Selection {
  /** The nodes named, in document order, each once; empty when there is an error or the result is not nodes. */
  readonly matches: readonly Selected[];
  /** What a form resolver made, when the address names something other than nodes. */
  readonly result?: { readonly kind: 'other'; readonly type: string; readonly value: unknown };
  /** Errors (then no matches and no result), or the resolvers' warnings and infos. */
  readonly issues: readonly Issue[];
  /** Reserved: `false` when a resolver said its result covers only what is loaded. */
  readonly complete?: boolean;
  readonly pending?: unknown;
}

/**
 * What a pattern names, with the addresses of the nodes (a relative one, as text or a pattern, is
 * `repr.tree.address.relative`: resolve it against its holder first): an id segment steps to the child with that id, a
 * form to every addressable child fitting it (or to its resolver's result), and `subtree` adds every addressable node
 * below each. All ids is a walk of O(depth × fan-out). The walk keeps one path stack; an address is copied per match
 * only.
 */
export function selectAddress(root: Node, address: AddressPattern | string, options: SelectOptions): Selection {
  let pattern: AddressPattern;
  if (typeof address === 'string') {
    const parsed = parseAddress(address);
    if (!parsed.pattern) return { matches: [], issues: parsed.issues };
    pattern = parsed.pattern;
  } else {
    pattern = address;
    const wrong = patternIssue(pattern);
    if (wrong) return { matches: [], issues: [wrong] };
    if (pattern.up !== undefined)
      return refuse(
        'repr.tree.address.relative',
        'An unresolved relative address names nothing',
        'resolve it against its holder (resolveRelative)',
      );
  }
  const { limit, kinds, resolvers } = options;
  if (!isCount(limit)) return refuse('repr.tree.address.option', 'The limit is not a non-negative integer or Infinity');
  if (options.maxDepth !== undefined && !isCount(options.maxDepth))
    return refuse('repr.tree.address.option', 'The maxDepth is not a non-negative integer or Infinity');
  const maxDepth = Math.min(options.maxDepth ?? MaxDepth, MaxDepth);
  const segments = pattern.segments;
  const resolved = (s: Segment) => typeof s !== 'string' && !!resolvers && own(resolvers, s.kind) !== undefined;
  if (kinds) {
    for (let i = 0; i < segments.length; i++) {
      const s = segments[i];
      if (typeof s === 'string' || resolved(s) || knownKinds(s, kinds)) continue;
      const known = [...kinds].slice(0, 20).join(', ') + (kinds.size > 20 ? ', …' : '');
      const message = `A query form (segment ${i + 1}) names a kind the language does not have`;
      return { matches: [], issues: [issue('repr.tree.address.unknown_kind', message, undefined, `kinds: ${known}`)] };
    }
  }
  if (options.params) {
    for (let i = 0; i < segments.length; i++) {
      const s = segments[i];
      if (typeof s === 'string' || resolved(s)) continue;
      if (unknownFormKey(s, options.params) === undefined) continue;
      // the key is the spec's, not quoted: the segment says where
      const message = `A query form (segment ${i + 1}) names a param its kind does not have`;
      return { matches: [], issues: [issue('repr.tree.address.unknown_param', message)] };
    }
  }
  const { signal, deadline } = options;
  const timed = deadline !== undefined;
  /** The issue when the signal aborted or the deadline passed (each read once), else undefined. */
  const over = (): Issue | undefined =>
    signal?.aborted
      ? issue('repr.tree.address.cancelled', 'The selection was cancelled')
      : timed && performance.now() > deadline
        ? issue('repr.tree.address.deadline_exceeded', 'The selection ran past its deadline', undefined, 'narrow it')
        : undefined;
  const before = over();
  if (before) return { matches: [], issues: [before] };
  let visits = 0;
  /** Counts a visited node; every CancelEvery reads the signal and the clock (no allocation). */
  const visit = (): Issue | undefined => {
    if ((!signal && !timed) || ++visits < CancelEvery) return undefined;
    visits = 0;
    return over();
  };
  if (segments.some(resolved))
    return staged(root, pattern, { limit, maxDepth, resolvers: resolvers!, signal, deadline, visit, over });

  const matches: Selected[] = [];
  const path: string[] = [];
  let stop: Issue | undefined;
  const emit = (node: Node) => {
    if (matches.length >= limit) {
      stop = limitIssue(limit);
      return;
    }
    matches.push({ node, address: path.slice() });
  };
  const deeper = () => {
    if (path.length < maxDepth) return true;
    stop = depthIssue(maxDepth);
    return false;
  };
  const below = (node: Node) => {
    emit(node);
    const children = node.children;
    if (stop || !children) return;
    for (let k = 0; k < children.length; k++) {
      const id = children[k].id;
      if (id === undefined) continue;
      if ((stop = visit()) || !deeper()) return;
      path.push(id);
      below(children[k]);
      path.pop();
      if (stop) return;
    }
  };
  const step = (node: Node, i: number) => {
    if (i === segments.length) {
      if (pattern.subtree) below(node);
      else emit(node);
      return;
    }
    const children = node.children;
    if (!children) return;
    const s = segments[i];
    for (let k = 0; k < children.length; k++) {
      const child = children[k];
      const id = child.id;
      if (id === undefined) continue;
      if ((stop = visit())) return;
      if (typeof s === 'string' ? id !== s : !matchesForm(s, child)) continue;
      if (!deeper()) return;
      path.push(id);
      step(child, i + 1);
      path.pop();
      if (stop || typeof s === 'string') return; // ids are unique among siblings
    }
  };
  step(root, 0);
  return stop ? { matches: [], issues: [stop] } : { matches, issues: [] };
}

const limitIssue = (limit: number) =>
  issue(
    'repr.tree.address.limit_exceeded',
    `More than ${limit} matches`,
    undefined,
    'narrow the address, or raise the limit',
  );
const depthIssue = (maxDepth: number) =>
  issue('repr.tree.address.depth_exceeded', `The walk goes deeper than ${maxDepth} levels`);

/**
 * A pattern with resolved forms, segment by segment: what each prefix names is handed to the next step, nodes or a
 * resolver's result. The limit bounds the final matches; the signal and the deadline are read inside every step.
 */
function staged(
  root: Node,
  pattern: AddressPattern,
  o: {
    limit: number;
    maxDepth: number;
    resolvers: Readonly<Record<string, FormResolver>>;
    signal?: AbortSignal;
    deadline?: number;
    visit: () => Issue | undefined;
    over: () => Issue | undefined;
  },
): Selection {
  const failed = (issues: readonly Issue[]): Selection => ({ matches: [], issues });
  const fail = (message: string) => failed([issue('repr.tree.address.resolver', message)]);
  const carried: Issue[] = [];
  let complete: boolean | undefined;
  let pending: unknown;
  let named: Named = { kind: 'nodes', matches: [{ node: root, address: [] }] };
  for (let i = 0; i < pattern.segments.length; i++) {
    const s = pattern.segments[i];
    const late = o.over();
    if (late) return failed([late]);
    const resolver = typeof s === 'string' ? undefined : own(o.resolvers, s.kind);
    if (resolver) {
      const r = resolver({
        form: s as Node,
        prefix: named,
        root,
        limit: o.limit,
        maxDepth: o.maxDepth,
        signal: o.signal,
        deadline: o.deadline,
      });
      // a resolver's warnings never abort the selection: only its errors do
      if (r.issues && hasErrors(r.issues)) return failed(r.issues);
      if (r.issues) carried.push(...r.issues);
      if (r.complete === false) {
        complete = false;
        pending = r.pending;
      }
      if (!r.result) return fail(`The resolver of segment ${i + 1} gave no result`);
      named = r.result;
      continue;
    }
    if (named.kind !== 'nodes') return fail(`Segment ${i + 1} applies to nodes, and its prefix names a ${named.type}`);
    const next: Selected[] = [];
    for (const m of named.matches) {
      if (m.address.length >= o.maxDepth) return failed([depthIssue(o.maxDepth)]);
      for (const child of m.node.children ?? []) {
        if (child.id === undefined) continue;
        const stop = o.visit();
        if (stop) return failed([stop]);
        if (typeof s === 'string' ? child.id !== s : !matchesForm(s, child)) continue;
        next.push({ node: child, address: [...m.address, child.id] });
        if (typeof s === 'string') break;
      }
    }
    named = { kind: 'nodes', matches: next };
  }
  const done = (sel: Omit<Selection, 'issues'>): Selection => ({
    ...sel,
    issues: carried,
    ...(complete === false ? { complete, pending } : {}),
  });
  if (named.kind !== 'nodes') {
    if (pattern.subtree) return fail(`/* applies to nodes, and the address names a ${named.type}`);
    return done({ matches: [], result: named });
  }
  if (!pattern.subtree) {
    if (named.matches.length > o.limit) return failed([limitIssue(o.limit)]);
    return done({ matches: named.matches });
  }
  // every addressable node below each, each once (a resolver's nodes may hold one another); one path stack per root
  const out: Selected[] = [];
  const seen = new Set<Node>();
  let stop: Issue | undefined;
  for (const m of named.matches) {
    const path: Segment[] = m.address.slice();
    const below = (node: Node) => {
      if (seen.has(node)) return;
      seen.add(node);
      if (out.length >= o.limit) {
        stop = limitIssue(o.limit);
        return;
      }
      out.push({ node, address: path.slice() });
      for (const child of node.children ?? []) {
        if (child.id === undefined) continue;
        if ((stop = o.visit())) return;
        if (path.length >= o.maxDepth) {
          stop = depthIssue(o.maxDepth);
          return;
        }
        path.push(child.id);
        below(child);
        path.pop();
        if (stop) return;
      }
    };
    below(m.node);
    if (stop) return failed([stop]);
  }
  return done({ matches: out });
}
