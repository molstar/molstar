/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Addresses (_spec/README.md "Addresses"): an id is local, unique among its siblings; a node's address
// is the path of ids from the root, `/data/p53/features`, as an IPv6 address is a path of groups. The root is `/`. A
// node's address is a prefix of every address below it, so `/data/*` names a subtree. There is no elision: a search at
// any depth is the query language's.
//
// A segment may also be a query form, `(kind :key value …)`: by default it selects the addressable children of the
// node(s) before it by kind and params (plain child selection); a caller's form resolver table gives a form kind
// another meaning (a range, an item, a rect), whose result may be no nodes at all.
//
//   address  = "/" | ("/" step)+ ["/*"]
//   relative = ("." ("/" step)* | ".." ("/" "..")* ("/" step)*) ["/*"]
//   step     = id | form
//   form     = "(" head value* (":" key value)* ")"
//   head     = kind | operator
//   value    = atom | list | form | address
//   list     = "[" value* "]"
//
// A relative address (`.`, `./a`, `../c`) is read only where a reader asks for it (`relative`): it names a node from its
// holder, the node whose value holds it, and is resolved against the holder's address (`resolveRelative`). Every other
// reader refuses it, so a relative pattern never reaches one that reads its segments as from the root.
//
// Positional values (a form's `args`) come before its keyword params: an expression's operands (`(> (prop b) 60)`),
// which the language reading the form accepts or refuses; the operator kinds (`OperatorKinds`) are heads too, as in a
// tree.
//
// Resolution, matching and selection are select.ts's.
//
// Forms are read here by their own small reader (the tree knows no codec; the S-expression codec reads an address
// word through this one); values may be lists, strings and addresses; atoms are atoms.ts's (a word that parses as a
// JavaScript number is a number), and selection takes a form-resolver table.

import { fromBase64 } from '../../util/base64.js';
import {
  type AtomsDialect,
  Delimiter,
  isRelativeWord,
  KeywordPattern,
  printAtom,
  printKey,
  readQuoted,
  readWord,
  TaggedAtomKeys,
} from './atoms.js';
import { type Issue, issueOf, TreeIssues } from './issues.js';
import {
  type AddressAtom,
  addressAtomMint,
  bytes,
  isAddressAtom,
  isAtomObject,
  quantity,
  sym,
  UnitPattern,
} from './values.js';
import {
  type Atom,
  IdHint,
  IdPattern,
  isNode,
  isOperatorKind,
  isReservedKey,
  KindHint,
  KindPattern,
  MaxDepth,
  type Node,
  type Value,
} from './node.js';

/** The ids from the root, the root itself excluded (`[]` is the root). */
export type Address = readonly string[];

/** One step of an address pattern: an id, or a query form (a node with a kind and params, no id, no children). */
export type Segment = string | Node;

/**
 * An address, or with `subtree` every address it is a prefix of (`/a/*`); with forms among its segments, a set. With
 * `up` it is relative: `up` steps up from its holder (`..` each, `.` none), then its segments.
 */
export interface AddressPattern {
  readonly segments: readonly Segment[];
  readonly subtree: boolean;
  /** Absent for an address from the root; else how many `..` steps open it (`.` is 0). */
  readonly up?: number;
}

type Code = keyof typeof TreeIssues.codes;
const issue = (code: Code, message: string, offset?: number, hint?: string): Issue =>
  issueOf(TreeIssues, code, message, { offset, hint });

const FormHint =
  '(kind value … :key value …): positional values first; values are atoms, lists, addresses or nested forms; no id, no children';

/** Whether a form's head is a kind or an operator symbol. */
const isHead = (head: string) => KindPattern.test(head) || isOperatorKind(head);

/** Whether an address is `prefix` or below it, by ids. */
export const isUnder = (a: Address, prefix: Address): boolean =>
  a.length >= prefix.length && prefix.every((s, i) => a[i] === s);

/**
 * Whether a pattern is only ids from the root: it then names at most one node (or one subtree), found in O(depth ×
 * fan-out). An unresolved relative pattern is not: it names nothing until resolved against its holder.
 */
export function isExactAddress(pattern: AddressPattern): boolean {
  return pattern.up === undefined && pattern.segments.every((s) => typeof s === 'string');
}

// ---- printing ----

/**
 * The canonical text, forms on one line; a form's atoms in a dialect (`strings` by default: the canonical text, which
 * reads back the same in both, its atom objects tagged). A segment that is not a query form is a programmer error: this
 * throws.
 */
export function printAddress(segments: readonly Segment[], subtree = false, atoms: AtomsDialect = 'strings'): string {
  const path = printSegments(segments, atoms);
  return subtree ? `${path}/*` : path || '/';
}

/** A pattern's canonical text, relative or not: `./a`, `../../c/*`, `.`, `/a/b`. */
export function printPattern(pattern: AddressPattern, atoms: AtomsDialect = 'strings'): string {
  const { up } = pattern;
  if (up === undefined) return printAddress(pattern.segments, pattern.subtree, atoms);
  const head = up === 0 ? '.' : Array.from({ length: up }, () => '..').join('/');
  return `${head}${printSegments(pattern.segments, atoms)}${pattern.subtree ? '/*' : ''}`;
}

function printSegments(segments: readonly Segment[], atoms: AtomsDialect): string {
  let path = '';
  for (const s of segments) {
    if (typeof s === 'string') {
      if (!IdPattern.test(s)) throw new Error('An address segment is not an id');
      path += `/${s}`;
    } else {
      const why = formIssue(s);
      if (why) throw new Error(`An address segment is not a query form: ${why}`);
      path += `/${printForm(s, atoms)}`;
    }
  }
  return path;
}

/** A query form on one line: `(range :from 94 :to 292)`. */
function printForm(form: Node, atoms: AtomsDialect): string {
  let out = `(${form.kind}`;
  for (const v of form.args ?? []) out += ` ${printFormValue(v, atoms)}`;
  const params = form.params ?? {};
  // keys sorted: a form's canonical spelling does not depend on the order it was written in
  for (const key of Object.keys(params).sort()) {
    if (params[key] === undefined) continue;
    out += ` ${printKey(key)} ${printFormValue(params[key], atoms)}`;
  }
  return `${out})`;
}

function printFormValue(v: Value, atoms: AtomsDialect): string {
  if (isNode(v)) return printForm(v, atoms);
  if (Array.isArray(v)) return `[${v.map((x) => printFormValue(x, atoms)).join(' ')}]`;
  return printAddressAtom(v as Atom, atoms, true);
}

/**
 * An atom as an address or the S-expression codec spells it in a dialect: under `strings` a canonical address string
 * bare; under `typed` an address atom bare outside an address (printed in the dialect, so it reads back as itself);
 * others by atoms.ts (`inAddress`: a form's value inside an address, where a unit with `/` is tagged).
 */
export function printAddressAtom(v: Atom, atoms: AtomsDialect = 'strings', inAddress = false): string {
  if (typeof v === 'string' && atoms === 'strings' && v.startsWith('/') && isCanonicalAddress(v)) return v;
  // a canonical relative address reads back as the same string under `strings` (the word rule); never inside an
  // address, where a nested relative address is refused: there it stays quoted
  if (typeof v === 'string' && atoms === 'strings' && !inAddress && isRelativeWord(v) && v.includes('/')) {
    const p = parseAddress(v, { relative: true }).pattern;
    if (p && printPattern(p) === v) return v;
  }
  if (isAddressAtom(v) && atoms === 'typed' && !inAddress) return printPattern(v.pattern, atoms);
  return printAtom(v, atoms, inAddress);
}

/**
 * Why a value is not a query form, or undefined: a node whose kind is a word or an operator symbol, no id, no
 * children, no custom data, no reserved key, positional values (`args`) and params atoms, lists of form values, or
 * nested query forms (no records, no columns).
 */
function formIssue(form: unknown): string | undefined {
  if (!isNode(form) || !isHead(form.kind)) return 'A query form is a node whose kind is a word or an operator';
  if (form.id !== undefined) return 'A query form has no id: an id is a segment of its own';
  if (form.children?.length || form.custom) return 'A query form has values and params only';
  if (form.args !== undefined && !Array.isArray(form.args)) return 'A query form’s positional values are a list';
  for (const v of form.args ?? []) {
    const why = formValueIssue(v);
    if (why) return why;
  }
  const params = form.params ?? {};
  for (const key of Object.keys(params)) {
    if (isReservedKey(key)) return 'A query form names a reserved key';
    const why = formValueIssue(params[key]);
    if (why) return why;
  }
  return undefined;
}

function formValueIssue(v: Value): string | undefined {
  if (isNode(v)) return formIssue(v);
  if (Array.isArray(v)) {
    for (const x of v) {
      const why = formValueIssue(x);
      if (why) return why;
    }
    return undefined;
  }
  // a nested address is part of the outer one (a string), never an atom of its own
  if (isAddressAtom(v)) return 'A query form holds a nested address as part of it, never as an address atom';
  return isAtom(v) || v === undefined ? undefined : 'A query form compares atoms, lists and nested forms only';
}

const isAtom = (v: unknown) =>
  v === null ||
  typeof v === 'string' ||
  typeof v === 'number' ||
  typeof v === 'bigint' ||
  typeof v === 'boolean' ||
  isAtomObject(v);

/** The issue of a pattern built in code, checked as `parseAddress` checks text, or undefined. */
export function patternIssue(pattern: AddressPattern): Issue | undefined {
  const { segments } = pattern;
  if (!Array.isArray(segments) || typeof pattern.subtree !== 'boolean')
    return issue('repr.tree.address.syntax', 'A pattern is {segments, subtree}');
  if (segments.length > MaxDepth) return issue('repr.tree.address.depth_exceeded', `More than ${MaxDepth} segments`);
  const { up } = pattern;
  if (up !== undefined && !(Number.isInteger(up) && up >= 0 && up <= MaxDepth))
    return issue('repr.tree.address.syntax', 'A relative pattern steps up a count of levels');
  for (let i = 0; i < segments.length; i++) {
    const s: unknown = segments[i];
    if (typeof s === 'string') {
      if (!IdPattern.test(s))
        return issue('repr.tree.address.syntax', `Segment ${i + 1} is not an id`, undefined, IdHint);
      continue;
    }
    const why = formIssue(s);
    if (why) return issue('repr.tree.address.form', `${why} (segment ${i + 1})`, undefined, FormHint);
  }
  return undefined;
}

// ---- reading ----

/** How an address text is read. */
export interface ParseAddressOptions {
  /** The dialect of a form's words (`strings` by default). */
  readonly atoms?: AtomsDialect;
  /**
   * Read a relative address too (`.`, `./a`, `../c`), its pattern with `up`; by default one is
   * `repr.tree.address.relative`, so a reader that reads segments from the root never meets one.
   */
  readonly relative?: boolean;
}

/**
 * `/`, `/a/b`, `/a/b/*`, `/*`, `/data/p53/(range :from 94 :to 292)`; with `relative`, `.`, `./a`, `../../c/*` too;
 * strictly. Issues carry an offset into the text, never the text. A form's words read in the dialect `atoms`
 * (`strings` by default); id steps, kinds and keys are always strings, and an address nested in a form is a string
 * (part of this one, never an atom of its own) and never relative.
 */
export function parseAddress(
  text: string,
  options: ParseAddressOptions = {},
): { pattern?: AddressPattern; issues: readonly Issue[] } {
  return parseAddressIn(text, 0, text.length, 0, options.atoms, options.relative);
}

/** Whether the text at `i` opens a relative address: `.` or `..`, then `/` or the end of `end`. */
function opensRelative(text: string, i: number, end: number): boolean {
  if (text[i] !== '.') return false;
  const j = text[i + 1] === '.' ? i + 2 : i + 1;
  return j === end || text[j] === '/' || Delimiter.test(text[j] ?? ' ');
}

const RelativeHint = 'a relative address (., ./a, ../c) is read where it has a holder: a ref in a tree';

/** `parseAddress` of `text` between `start` and `end`, offsets into the whole text (an address word in a spec). */
export function parseAddressIn(
  text: string,
  start: number,
  end: number,
  depth = 0,
  atoms: AtomsDialect = 'strings',
  relative = false,
): { pattern?: AddressPattern; issues: readonly Issue[] } {
  const fail = (code: Code, message: string, offset: number, hint?: string) => ({
    issues: [issue(code, message, offset, hint)],
  });
  let up: number | undefined;
  let i = start;
  if (start < end && opensRelative(text, start, end)) {
    if (!relative)
      return fail(
        'repr.tree.address.relative',
        'A relative address where one from the root is read',
        start,
        RelativeHint,
      );
    // `.`, or `..` then `/..` each
    if (text[i + 1] === '.') {
      up = 1;
      i += 2;
      while (
        i + 2 < end &&
        text[i] === '/' &&
        text[i + 1] === '.' &&
        text[i + 2] === '.' &&
        (i + 3 === end || text[i + 3] === '/')
      ) {
        if (up === MaxDepth) return fail('repr.tree.address.depth_exceeded', `More than ${MaxDepth} segments`, i);
        up++;
        i += 3;
      }
    } else {
      up = 0;
      i += 1;
    }
    if (i === end) return { pattern: { segments: [], subtree: false, up }, issues: [] };
  } else {
    if (start >= end || text[start] !== '/')
      return fail('repr.tree.address.syntax', 'An address opens with /, or ., or ..', start);
    if (end - start === 1) return { pattern: { segments: [], subtree: false }, issues: [] };
  }
  const segments: Segment[] = [];
  let subtree = false;
  if (text[i] !== '/') return fail('repr.tree.address.syntax', 'A segment ends at / or at the end', i);
  while (i < end) {
    const from = ++i; // past a `/`
    if (text[from] === '(') {
      const r = readForm(text, from, end, depth + 1, atoms);
      if ('issue' in r) return { issues: [r.issue] };
      if (segments.length === MaxDepth)
        return fail('repr.tree.address.depth_exceeded', `More than ${MaxDepth} segments`, from);
      segments.push(r.form);
      i = r.next;
    } else {
      let next = text.indexOf('/', from);
      if (next < 0 || next > end) next = end;
      const part = text.slice(from, next);
      if (part === '*') {
        if (next !== end) return fail('repr.tree.address.syntax', '* ends an address', from);
        subtree = true;
      } else if (!IdPattern.test(part)) return fail('repr.tree.address.syntax', 'A segment is not an id', from, IdHint);
      else if (segments.length === MaxDepth)
        return fail('repr.tree.address.depth_exceeded', `More than ${MaxDepth} segments`, from);
      else segments.push(part);
      i = next;
    }
    if (i < end && text[i] !== '/') return fail('repr.tree.address.syntax', 'A segment ends at / or at the end', i);
    if (i === end - 1) return fail('repr.tree.address.syntax', 'An address does not end with /', i);
  }
  return { pattern: { segments, subtree, ...(up !== undefined ? { up } : {}) }, issues: [] };
}

/**
 * The absolute pattern a relative one names from its holder (the address of the node whose value holds it): `up`
 * levels above the holder, then its segments. An absolute pattern is itself. No holder (content without an address) or
 * a step above the root is `repr.tree.address.relative`.
 */
export function resolveRelative(
  pattern: AddressPattern,
  holder: Address | undefined,
): { pattern?: AddressPattern; issues: readonly Issue[] } {
  const { up } = pattern;
  if (up === undefined) return { pattern, issues: [] };
  const fail = (message: string) => ({
    issues: [issue('repr.tree.address.relative', message, undefined, RelativeHint)],
  });
  if (!holder) return fail('A relative address in content with no address has no holder to start from');
  if (up > holder.length) return fail('A relative address steps above the root');
  const segments = [...holder.slice(0, holder.length - up), ...pattern.segments];
  if (segments.length > MaxDepth)
    return { issues: [issue('repr.tree.address.depth_exceeded', `More than ${MaxDepth} segments`)] };
  return { pattern: { segments, subtree: pattern.subtree }, issues: [] };
}

type Read<T> = { readonly issue: Issue } | ({ readonly next: number } & T);

const isSpace = (c: string) => c === ' ' || c === '\t' || c === '\r' || c === '\n';

function skipSpace(text: string, i: number, end: number): number {
  while (i < end && isSpace(text[i])) i++;
  return i;
}

/** The end of the word at `i`: up to a delimiter. */
function wordEnd(text: string, i: number, end: number): number {
  while (i < end && !Delimiter.test(text[i])) i++;
  return i;
}

/**
 * The end of an address word at `i` (at its `/`): through balanced query forms (strings inside honoured), up to a
 * delimiter outside them; -1 when a form does not close.
 */
export function addressWordEnd(text: string, i: number, end: number): number {
  while (i < end && (text[i] === '(' || !Delimiter.test(text[i]))) {
    if (text[i] !== '(') i++;
    else {
      const close = formEnd(text, i, end);
      if (close < 0) return -1;
      i = close;
    }
  }
  return i;
}

/** The offset just past the form opening at `start`, or -1: brackets balanced outside strings, no comments. */
export function formEnd(text: string, start: number, end: number): number {
  let depth = 0;
  for (let i = start; i < end; i++) {
    const c = text[i];
    if (c === '"') {
      i++;
      while (i < end && text[i] !== '"') i += text[i] === '\\' ? 2 : 1;
      if (i >= end) return -1;
    } else if (c === ';') return -1;
    else if (c === '(') depth++;
    else if (c === ')' && --depth === 0) return i + 1;
  }
  return -1;
}

/** A query form at `i` (at its `(`). */
function readForm(text: string, i: number, end: number, depth: number, atoms: AtomsDialect): Read<{ form: Node }> {
  const syntax = (message: string, at: number, hint?: string) => ({
    issue: issue('repr.tree.address.syntax', message, at, hint),
  });
  if (depth > MaxDepth)
    return {
      issue: issueOf(TreeIssues, 'repr.tree.depth_exceeded', `Nested deeper than ${MaxDepth} levels`, { offset: i }),
    };
  const open = i;
  i = skipSpace(text, i + 1, end);
  // the head token as the S-expression reader reads it (_spec/codecs.md "Atoms' spelling"): a word to a delimiter, but
  // one opening with `/` an address word through its forms, so `(/ a b)` divides and `(/(x) 1)` is a head that is an
  // address, refused as a kind
  const headEnd = text[i] === '/' ? addressWordEnd(text, i, end) : wordEnd(text, i, end);
  if (headEnd < 0) return syntax('An unclosed query form', i);
  const head = text.slice(i, headEnd);
  if (!head || head.startsWith(':'))
    return { issue: issue('repr.tree.address.form', 'A query form opens with its kind', i, FormHint) };
  if (!isHead(head))
    return { issue: issueOf(TreeIssues, 'repr.tree.node.kind', 'Not a kind', { offset: i, hint: KindHint }) };
  i = headEnd;
  let params: Record<string, Value> | undefined;
  let args: Value[] | undefined;
  for (;;) {
    i = skipSpace(text, i, end);
    if (i >= end) return syntax('An unclosed query form', open);
    if (text[i] === ')') {
      i++;
      break;
    }
    if (text[i] !== ':') {
      // a positional value: before every keyword param
      if (params)
        return { issue: issue('repr.tree.address.form', 'A positional value after a keyword param', i, FormHint) };
      const v = readValue(text, i, end, depth, atoms);
      if ('issue' in v) return v;
      (args ??= []).push(v.value);
      i = v.next;
      continue;
    }
    const keyAt = i;
    let key: string;
    if (text[i + 1] === '"') {
      const q = readQuoted(text, i + 1, end);
      if (!q) return syntax('An unterminated or malformed keyword', i);
      [key, i] = q;
    } else {
      const e = wordEnd(text, i + 1, end);
      key = text.slice(i + 1, e);
      if (!KeywordPattern.test(key))
        return syntax('Not a keyword', i, 'a letter or _, then letters, digits, _ or -; or quote it, :"…"');
      i = e;
    }
    if (isReservedKey(key))
      return {
        issue: issueOf(TreeIssues, 'repr.tree.value.reserved_key', 'A reserved key', {
          offset: keyAt,
          hint: 'kind, __proto__, $…',
        }),
      };
    params ??= {};
    if (Object.hasOwn(params, key))
      return { issue: issue('repr.tree.address.form', 'A query form names a key twice', keyAt) };
    i = skipSpace(text, i, end);
    const v = readValue(text, i, end, depth, atoms);
    if ('issue' in v) return v;
    params[key] = v.value;
    i = v.next;
  }
  const form: Node = { kind: head, ...(args ? { args } : {}), ...(params ? { params } : {}) };
  return { form, next: i };
}

/** A form value at `i`: an atom, a string, a list, a nested form or an address. */
function readValue(text: string, i: number, end: number, depth: number, atoms: AtomsDialect): Read<{ value: Value }> {
  if (i >= end || text[i] === ')' || text[i] === ']')
    return { issue: issue('repr.tree.address.form', 'A keyword has no value', i, FormHint) };
  const c = text[i];
  if (c === '(' && text.startsWith(':$', skipSpace(text, i + 1, end))) return readTaggedForm(text, i, end, atoms);
  if (c === '(') {
    const r = readForm(text, i, end, depth + 1, atoms);
    return 'issue' in r ? r : { value: r.form, next: r.next };
  }
  if (c === '[') {
    if (depth + 1 > MaxDepth)
      return {
        issue: issueOf(TreeIssues, 'repr.tree.depth_exceeded', `Nested deeper than ${MaxDepth} levels`, { offset: i }),
      };
    const items: Value[] = [];
    let j = i + 1;
    for (;;) {
      j = skipSpace(text, j, end);
      if (j >= end) return { issue: issue('repr.tree.address.syntax', 'An unclosed list', i) };
      if (text[j] === ']') return { value: items, next: j + 1 };
      const v = readValue(text, j, end, depth + 1, atoms);
      if ('issue' in v) return v;
      items.push(v.value);
      j = v.next;
    }
  }
  if (c === '"') {
    const q = readQuoted(text, i, end);
    if (!q) return { issue: issue('repr.tree.address.syntax', 'An unterminated or malformed string', i) };
    return { value: q[0], next: q[1] };
  }
  if (c === '/') {
    const e = addressWordEnd(text, i, end);
    if (e < 0) return { issue: issue('repr.tree.address.syntax', 'An unclosed query form in an address', i) };
    const r = parseAddressIn(text, i, e, depth + 1);
    if (!r.pattern) return { issue: r.issues[0] };
    return { value: printAddress(r.pattern.segments, r.pattern.subtree), next: e };
  }
  if (c === ':') return { issue: issue('repr.tree.address.form', 'A keyword has no value', i, FormHint) };
  // `./b` and `../c` would be a nested relative address; a bare `.` or `..` stays a word (a blank insertion code)
  if (opensRelative(text, i, end) && (text[i + 1] === '/' || (text[i + 1] === '.' && text[i + 2] === '/')))
    return {
      issue: issue('repr.tree.address.relative', 'A relative address inside a form of another', i, RelativeHint),
    };
  const e = wordEnd(text, i, end);
  const atom = e > i ? readWord(text.slice(i, e), atoms) : undefined;
  if (atom === undefined) return { issue: issue('repr.tree.address.syntax', 'Not a word', i, 'quote it for a string') };
  return { value: atom, next: e };
}

/**
 * A tagged atom form's item as a reader read it: a quoted string, a word (its text, and its atom in the dialect) or an
 * address (a string, or an address atom where the dialect reads one).
 */
export type TaggedItem =
  | { readonly t: 'string'; readonly value: string }
  | { readonly t: 'word'; readonly text: string; readonly value: Atom };

/**
 * The atom of a tagged form, the same in both dialects: `(:$sym a)` (a word or a string, its text the name),
 * `(:$q 7.1 uM)` (a number, then a unit word or string), `(:$addr "/a/b")` (an address string, or an address), `(:$bytes
 * "AQI=")` (base-64); undefined when it does not read (`repr.tree.value.tag`).
 */
export function readTaggedAtom(tag: string, items: readonly TaggedItem[]): Atom | undefined {
  const text = (x: TaggedItem | undefined) => (x?.t === 'string' ? x.value : x?.text);
  if (tag === '$sym') return items.length === 1 ? sym(text(items[0])!) : undefined;
  if (tag === '$q') {
    const unit = text(items[1]);
    const word = items[0]?.t === 'word' ? items[0].value : undefined;
    // a measure, not an id: digits past the exact range are the nearest number
    const value = typeof word === 'bigint' ? Number(word) : word;
    return items.length === 2 && typeof value === 'number' && unit !== undefined && UnitPattern.test(unit)
      ? quantity(value, unit)
      : undefined;
  }
  if (items.length !== 1) return undefined;
  const v = items[0].value;
  if (tag === '$addr') {
    if (isAddressAtom(v)) return v;
    const p = typeof v === 'string' ? parseAddress(v, { relative: true }).pattern : undefined;
    return p && addressAtomOf(p);
  }
  if (tag === '$bytes') {
    const data = fromBase64(text(items[0])!);
    return data && bytes(data);
  }
  return undefined;
}

/** A tagged atom form inside an address, `(:$q 2 "kT/nm2")`, at its `(`. */
function readTaggedForm(text: string, i: number, end: number, atoms: AtomsDialect): Read<{ value: Value }> {
  const malformed = () => ({
    issue: issueOf(TreeIssues, 'repr.tree.value.tag', 'A malformed tagged atom', { offset: i, hint: '(:$q 2 uM)' }),
  });
  let j = skipSpace(text, i + 1, end);
  const tagEnd = wordEnd(text, j + 1, end);
  const tag = text.slice(j + 1, tagEnd);
  if (!TaggedAtomKeys.has(tag)) return malformed();
  if (tag === '$addr')
    return {
      issue: issue(
        'repr.tree.address.form',
        'A nested address is part of this one, never an address atom',
        i,
        FormHint,
      ),
    };
  const items: TaggedItem[] = [];
  for (j = skipSpace(text, tagEnd, end); j < end && text[j] !== ')'; j = skipSpace(text, j, end)) {
    if (text[j] === '"') {
      const q = readQuoted(text, j, end);
      if (!q) return malformed();
      items.push({ t: 'string', value: q[0] });
      j = q[1];
    } else {
      const e = text[j] === '/' ? addressWordEnd(text, j, end) : wordEnd(text, j, end);
      const word = e > j ? text.slice(j, e) : '';
      const value = word.startsWith('/') ? word : readWord(word, atoms);
      if (value === undefined) return malformed();
      items.push({ t: 'word', text: word, value });
      j = e;
    }
  }
  const atom = j < end ? readTaggedAtom(tag, items) : undefined;
  return atom === undefined ? malformed() : { value: atom, next: j + 1 };
}

/** The one maker of address atoms (values.ts hands it out once). */
const mintAddress = addressAtomMint();

/**
 * The address atom of a pattern (a codec's, read from text): its text the canonical printing, the pattern checked as
 * `parseAddress` checks text and frozen to its leaves, so the text and the pattern never disagree. A pattern that is not
 * one is a programmer error: this throws.
 */
export function addressAtomOf(pattern: AddressPattern): AddressAtom {
  const why = patternIssue(pattern);
  if (why) throw new Error(`Not an address pattern: ${why.message}`);
  return mintAddress(printPattern(pattern), deepFreeze(pattern));
}

/** A value frozen to its leaves (an address's forms, their args and params, nested lists and forms). */
function deepFreeze<T>(v: T): T {
  if (typeof v === 'object' && v !== null && !Object.isFrozen(v) && !isAtomObject(v)) {
    for (const x of Object.values(v)) deepFreeze(x);
    Object.freeze(v);
  }
  return v;
}

/**
 * The address atom of `text`, relative or not, its `text` the canonical printing (_spec/README.md "Values"); a malformed
 * address is a programmer error: this throws (a codec reports one as issues).
 */
export function address(text: string): AddressAtom {
  const { pattern } = parseAddress(text, { relative: true });
  if (!pattern) throw new Error('Not an address');
  return addressAtomOf(pattern);
}

/** Whether `text` is an address in its canonical spelling (the printers write such a string as a bare word). */
export function isCanonicalAddress(text: string): boolean {
  const { pattern } = parseAddress(text);
  return !!pattern && printAddress(pattern.segments, pattern.subtree) === text;
}

/**
 * The address an exact one-node address names, printed canonically; undefined when it is not one (not a string or an
 * address atom, not an address, a relative one, a query form, `/*`, or the root). An address atom is read by its text:
 * a ref as normalized and as written read alike.
 */
export function exactAddress(text: unknown): string | undefined {
  if (isAddressAtom(text)) text = text.text;
  if (typeof text !== 'string') return undefined;
  const p = parseAddress(text);
  if (p.issues.length || !p.pattern || p.pattern.subtree || !isExactAddress(p.pattern) || !p.pattern.segments.length)
    return undefined;
  return printAddress(p.pattern.segments as Address);
}
