/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression printing of the tree and its reader (_spec/README.md "Codecs"; format.md): for people, docs, tests
// and agents; never a file type, never stored. The reader lowers the same spelling to the same tree: a column in a
// declared column param (the printer is given the language) prints as a list, any other tagged,
// `(:$column int32 :values [1 2])`, and an address atom in a declared plain ref param bare (normalization reads it
// back), any other tagged under `strings`, `(:$addr "/a")`; past its head a column is elided in a brace form the reader refuses,
// `{float32 × 3,000,000: 0.12 0.15 …}`.
//
//   node    (kind [id] :param value … :$custom (…) child …)   a word head; an optional id; keyword params; custom
//                                                 data under the reserved keyword `:$custom`; children are forms
//   value   atom | [value …] | (:key value …) | node      a list, a record (a form opening with a keyword or empty), a node
//   atoms   tree/atoms.ts: "string" or a bare word (94A, #ff0000), numbers as JavaScript reads them, nan, +inf, -inf,
//           123n, true, false, nil; the tagged forms (:$sym a) (:$q nan uM) (:$addr "/a/b") (:$bytes "AQI=")
//   address /data/p53/(range :from 94 :to 292)   a word opening with `/` is an address, read through its query forms
//                                                 (tree/address.ts): a string value in its canonical spelling, an
//                                                 address atom under `typed`
//   ;       a comment, to the end of the line; a run of them on adjacent lines is one comment remark where read
//   remark  (@type "text" :key value … :$at anchor)   a remark; `:$at` only where its place does not say its anchor
//
// A printing, not the canonical text (that is the hash's). Atoms are tree/atoms.ts's, in the reader's and the printer's
// dialect (`atoms`: `strings` by default, a word that is no number a string; `typed`, a symbol or a quantity); a node's
// kind and id and a keyword are words read as strings in both. `:$custom` holds custom data, columns are elided, and
// definitions' declared params wait for definitions. Remarks (remarks.ts) print unless `remarks: false`; they are read
// only when asked (`ReadOptions.remarks`), else skipped, the `;` comments and the `(@…)` forms alike.

import { CodecIssues, type Codec, type DecodeOptions, type Decoded } from '../../codec/codec.js';
import { type ColumnPlaces, declaredColumnPlaces, type Language } from '../../schema/index.js';
import { addressAtomOf, readTaggedAtom, type TaggedItem } from '../../tree/address.js';
import { TaggedAtomKeys } from '../../tree/atoms.js';
import { isAddressAtom, isAtomObject, isSym } from '../../tree/values.js';
import { AtKey, commentLines, type PrintRemarks, type Placed, type Printed, placeRemarks } from './remarks.js';
import {
  addressWordEnd,
  assertKeys,
  assertPrintable,
  type Atom,
  type AtomsDialect,
  CategoryColumn,
  type Column,
  type ColumnType,
  ColumnTypes,
  categoryFromCodes,
  columnType,
  Delimiter,
  IdHint,
  IdPattern,
  type Issue,
  isColumn,
  isNode,
  isRecord,
  isReservedKey,
  issueOf,
  KeywordPattern,
  KindHint,
  KindPattern,
  MaxDepth,
  anchorMisfit,
  anchorOf,
  type Node,
  parseAddressIn,
  printAddress,
  printAddressAtom,
  printKey,
  readQuoted,
  readWord,
  type Remark,
  type RemarkAnchor,
  TreeIssues,
  type TreePath,
  toColumn,
  type Value,
  type ValueRecord,
} from '../../tree/index.js';

/** Reserved: never in a word, so a later spelling may use them. */
const RESERVED = /[{},]/;
/** The keyword custom data is spelled under: `$` keeps it apart from every param. */
const CustomKey = '$custom';
/** The keyword a tagged column is spelled with: `(:$column int32 :values [1 2])`. */
const ColumnKey = '$column';
/** An elided column's opening, a brace form no value reads as (braces are reserved): `{float32 × `. */
const ELIDED = new RegExp(`^\\{(${ColumnTypes.join('|')}) ×`);

// ---- reading ----

/**
 * An atom's `word`: it was written bare and reads as a string under `strings` (a kind, an id); `text` is then what was
 * written (under `typed` its `value` is a symbol or a quantity, but a kind and an id are its text).
 */
type SNode =
  | { readonly t: 'list' | 'vector'; readonly items: SNode[]; readonly start: number }
  | { readonly t: 'atom'; readonly value: Atom; readonly word: boolean; readonly text?: string; readonly start: number }
  | { readonly t: 'keyword'; readonly name: string; readonly start: number }
  | { readonly t: 'comment'; readonly text: string; readonly start: number };

type Code = keyof typeof CodecIssues.codes | keyof typeof TreeIssues.codes;
const issue = (code: Code, message: string, offset: number, path?: TreePath, hint?: string): Issue =>
  code.startsWith('repr.codec.')
    ? issueOf(CodecIssues, code as keyof typeof CodecIssues.codes, message, { offset, path, hint })
    : issueOf(TreeIssues, code as keyof typeof TreeIssues.codes, message, { offset, path, hint });

/**
 * The forms of `text` between `start` and `end`, or its first syntax issue. Messages never quote the text: the offset
 * says where. A leading byte order mark is skipped; offsets count it.
 */
function read(
  text: string,
  atoms: AtomsDialect = 'strings',
  start = 0,
  end = text.length,
  remarks = false,
): { forms: SNode[]; error?: Issue } {
  const stack: { t: 'list' | 'vector'; items: SNode[]; start: number }[] = [];
  const top: SNode[] = [];
  const push = (s: SNode) => (stack.length ? stack[stack.length - 1].items : top).push(s);
  const fail = (message: string, offset: number, hint?: string, code: Code = 'repr.codec.sexpr.syntax') => ({
    forms: top,
    error: issue(code, message, offset, undefined, hint),
  });
  let i = start === 0 && text.charCodeAt(0) === 0xfeff ? 1 : start;
  while (i < end) {
    const c = text[i];
    if (c === ' ' || c === '\t' || c === '\r' || c === '\n') i++;
    else if (c === ';' && !remarks) while (i < end && text[i] !== '\n') i++;
    else if (c === ';') {
      // a run of `;` lines on adjacent lines is one comment: `; ` (or `;`) off each line, the lines joined
      const from = i;
      const lines: string[] = [];
      for (;;) {
        let j = i + 1;
        while (j < end && text[j] !== '\n') j++;
        let line = text.slice(i + 1, j);
        if (line.endsWith('\r')) line = line.slice(0, -1);
        lines.push(line.startsWith(' ') ? line.slice(1) : line);
        i = j;
        let k = i + 1;
        while (k < end && (text[k] === ' ' || text[k] === '\t')) k++;
        if (i >= end || k >= end || text[k] !== ';') break;
        i = k;
      }
      push({ t: 'comment', text: lines.join('\n'), start: from });
    } else if (c === '(' || c === '[') {
      if (stack.length === MaxDepth)
        return fail(`Nested deeper than ${MaxDepth} levels`, i, undefined, 'repr.tree.depth_exceeded');
      stack.push({ t: c === '(' ? 'list' : 'vector', items: [], start: i++ });
    } else if (c === ')' || c === ']') {
      const open = stack.pop();
      if (!open) return fail(`Unexpected ${c}`, i);
      if ((open.t === 'list') !== (c === ')')) return fail(`${c} closes the ${open.t} opened at ${open.start}`, i);
      // a remark form is skipped where remarks are not read, as a `;` comment is
      if (remarks || !isRemarkForm(open)) push(open);
      i++;
    } else if (c === '{' && ELIDED.test(text.slice(i, i + 16)))
      return fail('An elided column', i, CodecIssues.codes['repr.codec.sexpr.elided'].hint, 'repr.codec.sexpr.elided');
    else if (RESERVED.test(c)) return fail(`${c} is reserved`, i, 'quote a string that holds it');
    else if (c === '"') {
      const s = readQuoted(text, i, end);
      if (!s) return fail('An unterminated or malformed string', i);
      push({ t: 'atom', value: s[0], word: false, start: i });
      i = s[1];
    } else if (c === ':' && text[i + 1] === '"') {
      const s = readQuoted(text, i + 1, end);
      if (!s) return fail('An unterminated or malformed keyword', i);
      push({ t: 'keyword', name: s[0], start: i });
      i = s[1];
    } else if (c === '/') {
      // an address (tree/address.ts): a word through balanced query forms, `/data/p53/(range :from 94 :to 292)`
      const close = addressWordEnd(text, i, end);
      if (close < 0) return fail('An unclosed or malformed query form in an address', i);
      const { pattern, issues } = parseAddressIn(text, i, close, 0, atoms);
      if (!pattern) return { forms: top, error: issues[0] };
      const canonical = printAddress(pattern.segments, pattern.subtree);
      // under `typed` an address atom; the forms' words read in the dialect either way
      const value = atoms === 'typed' ? addressAtomOf(pattern) : canonical;
      push({ t: 'atom', value, word: true, text: canonical, start: i });
      i = close;
    } else {
      const from = i;
      while (i < end && !Delimiter.test(text[i])) i++;
      const raw = text.slice(from, i);
      if (c === ':') {
        const name = raw.slice(1);
        if (
          name !== CustomKey &&
          name !== ColumnKey &&
          name !== AtKey &&
          !TaggedAtomKeys.has(name) &&
          !KeywordPattern.test(name)
        )
          return fail('Not a keyword', from, 'a letter or _, then letters, digits, _ or -; or quote it, :"…"');
        push({ t: 'keyword', name, start: from });
        continue;
      }
      const atom = readWord(raw, atoms);
      if (atom === undefined) return fail('Not a word', from, 'quote it for a string');
      const word = atoms === 'strings' ? typeof atom === 'string' : typeof readWord(raw) === 'string';
      push({ t: 'atom', value: atom, word, text: raw, start: from });
    }
  }
  if (stack.length) return fail(`An unclosed ${stack[stack.length - 1].t}`, stack[stack.length - 1].start);
  return { forms: top };
}

/**
 * A form as the reader reads it, before it is a tree: a list `( … )`, a vector `[ … ]`, an atom (`word`: written bare)
 * or a keyword, each with its offset. For spellings over the tree's own (a patch's positional arguments): they read
 * their forms here and their values through `formToValue`, so atoms, nodes and issues are the tree's.
 */
export type Form = SNode;

/** How a reader reads forms: which kinds are data forms, and the dialect of its words. */
export interface ReadOptions {
  /** Kinds whose positional items are values (`args`), not an id and children; none by default. */
  readonly dataForms?: ReadonlySet<string>;
  /**
   * How a bare word reads (tree/atoms.ts): `strings` (the default) a string, `typed` a symbol or a quantity, an address
   * an address atom. A kind, an id and a keyword are strings in both; the tagged forms read the same in both.
   */
  readonly atoms?: AtomsDialect;
  /**
   * Read remarks (default false: skipped): a run of `;` lines as a comment remark, a `(@type …)` form as written, each
   * at the anchor its place gives (a comment before a child or a slot's node is its head, before a keyword that key's,
   * before a data form's positional value that arg's, before the closing bracket the tail) or its `:$at` says.
   */
  readonly remarks?: boolean;
}

const NoDataForms: ReadonlySet<string> = new Set();

/** Every top-level form of `text`, or its first syntax issue (an offset into the text). */
export function readForms(
  text: string,
  options: ReadOptions = {},
): { readonly forms: readonly Form[]; readonly issues: readonly Issue[] } {
  const { forms, error } = read(text, options.atoms, 0, text.length, options.remarks);
  return error ? { forms: [], issues: [error] } : { forms, issues: [] };
}

/** A form read as a tree value (an atom, a list, a record or a node), its issues at `path` (and their offsets). */
export function formToValue(
  form: Form,
  path: TreePath = [],
  options: ReadOptions = {},
): { readonly value: Value; readonly issues: Issue[] } {
  const issues: Issue[] = [];
  const value = toValue(form, path, issues, options.dataForms ?? NoDataForms);
  return { value, issues };
}

/** The tree of a text holding exactly one node, strictly; every shape issue with its offset and path. */
export function parseSexpr(text: string, options: ReadOptions = {}): Decoded {
  const { forms: all, error } = read(text, options.atoms, 0, text.length, options.remarks);
  if (error) return { issues: [error] };
  const issues: Issue[] = [];
  // remarks before the root are its head, after it its tail
  const forms = all.filter((f) => !isRemarkItem(f));
  const first = all.indexOf(forms[0]);
  const head = first < 0 ? all : all.slice(0, first);
  const tail = first < 0 ? [] : all.slice(first + 1);
  if (forms.length !== 1 || forms[0].t !== 'list') {
    const at = forms.length > 1 ? forms[1].start : (forms[0]?.start ?? 0);
    return { issues: [issue('repr.codec.sexpr.shape', 'The text must hold exactly one node, a form', at)] };
  }
  const data = options.dataForms ?? NoDataForms;
  const remarks = (xs: SNode[]) => withRemarks(xs, [], issues, data, () => {});
  const node = toNode(forms[0], [], issues, data, remarks(head), remarks(tail));
  return issues.length ? { issues } : { node, issues };
}

type DataForms = ReadonlySet<string>;

/** A remark read before its anchor is known: `at` only when its form says it (`:$at`). */
type Pending = Omit<Remark, 'at'> & { readonly at?: RemarkAnchor };
/** Where a node's remarks go: a remark at the anchor its place gives (or its own). */
type Place = (r: Pending, at: RemarkAnchor) => void;

/** A form `(@type …)`: a remark, read or skipped. */
function isRemarkForm(s: SNode): boolean {
  if (s.t !== 'list') return false;
  const head = s.items[0];
  return head?.t === 'atom' && head.word && (head.text ?? '').startsWith('@');
}

const isRemarkItem = (s: SNode) => s.t === 'comment' || isRemarkForm(s);

/** A comment run or a remark form `(@type "text"? :key value … :$at anchor?)`, or undefined (an issue said why). */
function remarkOf(s: SNode, path: TreePath, issues: Issue[], data: DataForms): Pending | undefined {
  if (s.t === 'comment') return { type: 'comment', text: s.text };
  if (s.t !== 'list') return undefined;
  const head = s.items[0] as Extract<SNode, { t: 'atom' }>;
  const type = head.text!.slice(1);
  const bad = (message: string, at: number) => {
    issues.push(issue('repr.codec.sexpr.shape', message, at, path, '(@type "text" :key value …)'));
    return undefined;
  };
  if (!KindPattern.test(type)) return bad('A remark form opens with @ and its type, a word', head.start);
  let k = 1;
  let text: string | undefined;
  const x = s.items[1];
  if (x?.t === 'atom' && !x.word && typeof x.value === 'string') {
    text = x.value;
    k = 2;
  }
  const rest: SNode[] = [];
  let at: RemarkAnchor | undefined;
  for (let i = k; i < s.items.length; i++) {
    const item = s.items[i];
    if (item.t !== 'keyword' || item.name !== AtKey) {
      rest.push(item);
      continue;
    }
    at = s.items[i + 1] && readAnchor(s.items[++i], data);
    if (!at) return bad('`:$at` is head, tail, (:key "k" :where "custom") or (:arg 0)', item.start);
  }
  const fields = pairs(rest, [...path, 'data'], issues, data, (_, offset) => {
    bad('A remark form holds its text, then keyword pairs', offset);
  });
  const remark: { -readonly [K in keyof Pending]: Pending[K] } = { type };
  if (text !== undefined) remark.text = text;
  if (fields && Object.keys(fields).length) remark.data = fields;
  if (at) remark.at = at;
  return remark;
}

/** An anchor as `:$at` spells it: `"head"`, `"tail"`, `(:key "k")`, `(:key "k" :where "custom")`, `(:arg 0)`. */
function readAnchor(s: SNode, data: DataForms): RemarkAnchor | undefined {
  const v = named(toValue(s, [], [], data));
  if (v === 'head' || v === 'tail') return v;
  if (!isRecord(v)) return undefined;
  const at: Record<string, unknown> = {};
  for (const k of Object.keys(v)) at[k] = named(v[k]);
  return anchorMisfit(at) ? undefined : anchorOf(at as RemarkAnchor);
}

/**
 * Reads the remark items of `items` as pending (an issue for a malformed one) and gives the others to `each` with the
 * remarks read just before them.
 */
function withRemarks(
  items: readonly SNode[],
  path: TreePath,
  issues: Issue[],
  data: DataForms,
  each: (s: SNode, before: Pending[]) => void,
): Pending[] {
  let pending: Pending[] = [];
  for (const s of items) {
    if (!isRemarkItem(s)) {
      each(s, pending);
      pending = [];
      continue;
    }
    const r = remarkOf(s, path, issues, data);
    if (r) pending.push(r);
  }
  return pending;
}

function toNode(
  s: Extract<SNode, { items: SNode[] }>,
  path: TreePath,
  issues: Issue[],
  data: DataForms,
  head: readonly Pending[] = [],
  tail: readonly Pending[] = [],
): Node {
  const [kindForm, ...items] = s.items;
  if (kindForm?.t !== 'atom' || !kindForm.word) {
    issues.push(
      issue('repr.codec.sexpr.shape', 'A node opens with its kind, a word', kindForm?.start ?? s.start, path),
    );
    return { kind: '' };
  }
  const kind = kindForm.text ?? (kindForm.value as string);
  if (!KindPattern.test(kind))
    issues.push(issue('repr.tree.node.kind', 'Not a kind', kindForm.start, [...path, 'kind'], KindHint));
  const node: {
    kind: string;
    id?: string;
    params?: Record<string, Value>;
    custom?: Record<string, Value>;
    children?: Node[];
    args?: Value[];
    remarks?: Remark[];
  } = { kind };
  const own: Remark[] = [];
  const place: Place = (r, at) => own.push({ ...r, at: r.at ?? at });
  for (const r of head) place(r, 'head');
  // remarks between the kind and an id are the node's head
  let rest = items;
  const lead = rest.findIndex((x) => !isRemarkItem(x));
  if (lead > 0 && rest[lead].t === 'atom' && !data.has(kind)) {
    for (const x of rest.slice(0, lead)) {
      const r = remarkOf(x, path, issues, data);
      if (r) place(r, 'head');
    }
    rest = rest.slice(lead);
  }
  const custom = (value: SNode, at: number, before: Pending[]) => {
    for (const r of before) place(r, 'tail');
    // a record only: never a list, a node, a column or an atom object (a tagged form); its keys' remarks by key
    const lead = value.t === 'list' ? value.items[0] : undefined;
    const tagged = lead?.t === 'keyword' && (lead.name === ColumnKey || TaggedAtomKeys.has(lead.name));
    const record = value.t === 'list' && !tagged && (!lead || lead.t === 'keyword' || isRemarkItem(lead));
    const v = record
      ? (pairs(value.items, [...path, 'custom'], issues, data, (_, o) => notRecord(o), undefined, place, 'custom') ??
        {})
      : toValue(value, [...path, 'custom'], issues, data);
    if (isRecord(v) && record) node.custom = v as Record<string, Value>;
    else notRecord(at);
  };
  const notRecord = (at: number) =>
    issues.push(issue('repr.codec.sexpr.shape', 'Custom data is a record, (:key value …)', at, [...path, 'custom']));
  if (data.has(node.kind)) {
    const params = pairs(
      rest,
      [...path, 'params'],
      issues,
      data,
      (item, _, before) => {
        node.args ??= [];
        const i = node.args.length;
        const hoist = (r: Pending) => place(r, { arg: i });
        // remarks before a form are its head; before any other value, the arg's
        const form = item.t === 'list' && !isRemarkForm(item) && item.items[0]?.t === 'atom' && item.items[0].word;
        if (!form) for (const r of before) hoist(r);
        node.args.push(toValue(item, [...path, 'args', i], issues, data, hoist, form ? before : []));
      },
      custom,
      place,
    );
    if (params) node.params = params;
    for (const r of tail) place(r, 'tail');
    if (own.length) node.remarks = own;
    return node;
  }
  let k = 0;
  if (rest[0]?.t === 'atom') {
    const at = rest[0];
    // an id is a string in both dialects: a word's text
    const id = at.word ? at.text : at.value;
    if (typeof id !== 'string' || !IdPattern.test(id))
      issues.push(issue('repr.tree.node.id', 'Not an id', at.start, [...path, 'id'], IdHint));
    else node.id = id;
    k = 1;
  }
  const params = pairs(
    rest.slice(k),
    [...path, 'params'],
    issues,
    data,
    (child, i, before) => {
      if (child.t === 'list' && child.items[0]?.t === 'atom' && child.items[0].word) {
        node.children ??= [];
        // a remark that says its anchor is this node's, never the child's head
        for (const r of before) if (r.at) place(r, r.at);
        const head = before.filter((r) => !r.at);
        node.children.push(toNode(child, [...path, 'children', node.children.length], issues, data, head));
      } else {
        for (const r of before) place(r, 'tail');
        issues.push(
          issue('repr.codec.sexpr.shape', 'After the id, a node holds keyword params and child nodes', i, path),
        );
      }
    },
    custom,
    place,
  );
  if (params) node.params = params;
  for (const r of tail) place(r, 'tail');
  if (own.length) node.remarks = own;
  return node;
}

/**
 * Keyword pairs; anything else goes to `other` (with the remarks read before it); `:$custom` to `custom` where a node
 * takes it. With `place` (a node's), remarks are anchored: before a keyword that key's (`where`: params, or custom
 * inside `:$custom`), inside a value its key's unless before a node's form, at the end the tail.
 */
function pairs(
  items: readonly SNode[],
  path: TreePath,
  issues: Issue[],
  data: DataForms,
  other: (s: SNode, offset: number, before: Pending[]) => void,
  custom?: (value: SNode, offset: number, before: Pending[]) => void,
  place?: Place,
  where?: 'custom',
): Record<string, Value> | undefined {
  let out: Record<string, Value> | undefined;
  let customSeen = false;
  let pending: Pending[] = [];
  const flush = (at: RemarkAnchor, rs = pending) => {
    if (place) for (const r of rs) place(r, at);
    if (rs === pending) pending = [];
  };
  for (let i = 0; i < items.length; i++) {
    const s = items[i];
    if (isRemarkItem(s)) {
      const r = remarkOf(s, path, issues, data);
      if (r) pending.push(r);
      continue;
    }
    if (s.t !== 'keyword') {
      other(s, s.start, pending);
      pending = [];
      continue;
    }
    const anchor: RemarkAnchor = s.name === CustomKey ? 'tail' : where ? { key: s.name, where } : { key: s.name };
    flush(anchor);
    // the remarks between a keyword and its value: a node's head, or the key's
    const before: Pending[] = [];
    let j = i + 1;
    for (; j < items.length && isRemarkItem(items[j]); j++) {
      const r = remarkOf(items[j], path, issues, data);
      if (r) before.push(r);
    }
    const value = items[j];
    if (!value || value.t === 'keyword') {
      flush(anchor, before);
      issues.push(issue('repr.codec.sexpr.shape', 'A keyword has no value', s.start, [...path, s.name]));
      i = j - 1;
      continue;
    }
    i = j;
    if (s.name === CustomKey && custom) {
      if (customSeen) issues.push(issue('repr.codec.sexpr.duplicate_key', 'A keyword given twice', s.start, path));
      else custom(value, s.start, before);
      customSeen = true;
      continue;
    }
    out ??= {};
    const hoist = (r: Pending) => place?.(r, anchor);
    if (isReservedKey(s.name))
      issues.push(
        issue('repr.tree.value.reserved_key', 'A reserved key', s.start, [...path, s.name], 'kind, __proto__, $…'),
      );
    else if (Object.hasOwn(out, s.name))
      issues.push(issue('repr.codec.sexpr.duplicate_key', 'A keyword given twice', s.start, [...path, s.name]));
    else out[s.name] = toValue(value, [...path, s.name], issues, data, hoist, before);
  }
  flush('tail');
  return out;
}

/**
 * A form as a value. Remarks inside it go to `hoist` (the anchor of the key or arg holding it), but those before a
 * node's form, which are its head (`head`: the ones read before this form).
 */
function toValue(
  s: SNode,
  path: TreePath,
  issues: Issue[],
  data: DataForms,
  hoist?: (r: Pending) => void,
  head: readonly Pending[] = [],
): Value {
  const lift = () => {
    if (hoist) for (const r of head) hoist(r);
  };
  if (s.t === 'atom') {
    lift();
    return s.value;
  }
  if (s.t === 'vector') {
    lift();
    const out: Value[] = [];
    const left = withRemarks(s.items, path, issues, data, (x, before) => {
      const form = x.t === 'list' && x.items[0]?.t === 'atom' && x.items[0].word;
      if (!form && hoist) for (const r of before) hoist(r);
      out.push(toValue(x, [...path, out.length], issues, data, hoist, form ? before : []));
    });
    if (hoist) for (const r of left) hoist(r);
    return out;
  }
  if (s.t === 'list') {
    const first = s.items[0];
    if (first?.t === 'atom' && first.word) {
      const node = toNode(s, path, issues, data);
      // a remark that says its anchor is the holder's, never the form's head
      if (hoist) for (const r of head) if (r.at) hoist(r);
      const own = head.filter((r) => !r.at);
      if (!own.length) return node;
      return { ...node, remarks: [...own.map((r) => ({ ...r, at: 'head' as const })), ...(node.remarks ?? [])] };
    }
    lift();
    if (first?.t === 'keyword' && first.name === ColumnKey) return taggedColumn(s.items, s.start, path, issues, data);
    if (first?.t === 'keyword' && TaggedAtomKeys.has(first.name)) return taggedAtom(first.name, s, path, issues);
    if (!first || first.t === 'keyword' || isRemarkItem(first))
      return (
        pairs(
          s.items,
          path,
          issues,
          data,
          (_, at) => issues.push(issue('repr.codec.sexpr.shape', 'A record holds keyword pairs only', at, path)),
          undefined,
          hoist && ((r) => hoist(r)),
        ) ?? {}
      );
  }
  lift();
  issues.push(
    issue(
      'repr.codec.sexpr.shape',
      'Not a value: a form opens with a kind word, a record with a keyword',
      s.start,
      path,
    ),
  );
  return null;
}

/** A tagged atom, `(:$sym a)`, `(:$q nan uM)`, `(:$addr "/a/b")`, `(:$bytes "AQI=")`: the same in both dialects. */
function taggedAtom(tag: string, s: Extract<SNode, { items: SNode[] }>, path: TreePath, issues: Issue[]): Value {
  const items: TaggedItem[] = [];
  for (const x of s.items.slice(1)) {
    if (x.t !== 'atom') break;
    items.push(
      x.text !== undefined ? { t: 'word', text: x.text, value: x.value } : { t: 'string', value: x.value as string },
    );
  }
  const atom = items.length === s.items.length - 1 ? readTaggedAtom(tag, items) : undefined;
  if (atom !== undefined) return atom;
  issues.push(issue('repr.tree.value.tag', 'A malformed tagged atom', s.start, path, '(:$sym a), (:$q 2 uM)'));
  return null;
}

/** A word's name under either dialect: a symbol read where a string is meant (a column's type, a category's entry). */
const named = (v: Value) => (isSym(v) ? v.name : v);

/**
 * A tagged column, `(:$column int32 :values [1 2])` or `(:$column category :dict [a b] :codes [0 1 -1])`, typed here;
 * one that does not read is `repr.tree.value.tag`.
 */
function taggedColumn(items: readonly SNode[], at: number, path: TreePath, issues: Issue[], data: DataForms): Value {
  const fields: Record<string, Value> = {};
  for (let i = 0; i + 1 < items.length; i += 2) {
    const k = items[i];
    if (k.t !== 'keyword') break;
    fields[k.name] = toValue(items[i + 1], path, issues, data);
  }
  // the same in both dialects: a type word, or a category's entries, read as symbols under `typed`
  if (fields[ColumnKey] !== undefined) fields[ColumnKey] = named(fields[ColumnKey]);
  if (Array.isArray(fields.dict)) fields.dict = fields.dict.map(named);
  const type = fields[ColumnKey];
  const keys = Object.keys(fields).sort().join(',');
  let column: Column | undefined;
  if (items.length % 2 === 0 && type === 'category' && keys === '$column,codes,dict') {
    const { dict, codes } = fields;
    if (
      Array.isArray(dict) &&
      dict.every((d) => typeof d === 'string') &&
      Array.isArray(codes) &&
      codes.every((c) => Number.isInteger(c) && (c as number) >= -1 && (c as number) < dict.length)
    )
      column = categoryFromCodes(dict as string[], codes as number[]);
  } else if (items.length % 2 === 0 && typeof type === 'string' && keys === '$column,values')
    column = ColumnTypes.includes(type as ColumnType) ? toColumn(type as ColumnType, fields.values) : undefined;
  if (column) return column;
  issues.push(issue('repr.tree.value.tag', 'A malformed tagged column', at, path, '(:$column int32 :values [1 2])'));
  return null;
}

// ---- printing ----

const WIDTH = 80;

/**
 * A layout spec: an atom's text; a form with its head and its parts (keyword or positional); a comment's `;` lines (a
 * part, never flat: it ends its line); a node's form after its head remarks (`pre`).
 */
type Doc = string | FormDoc | { readonly comment: string } | { readonly pre: readonly Doc[]; readonly doc: Doc };
type FormDoc = { readonly open: '(' | '['; readonly head?: string; readonly parts: readonly [string | null, Doc][] };

export interface PrintOptions {
  /** A column longer than this prints elided, its first `head` values shown (default 8). */
  readonly head?: number;
  /**
   * The language whose declared column params print as plain lists, and whose declared plain `ref` params print an
   * address atom bare; every other column is tagged (`(:$column int32 :values [1 2])`), every other address atom tagged
   * under `strings` (`(:$addr "/a")`). Without one, every column and (under `strings`) every address atom is tagged.
   */
  readonly language?: Language;
  /** The languages its slots name. */
  readonly languages?: (id: string) => Language | undefined;
  /**
   * The dialect it prints for (tree/atoms.ts, `ReadOptions.atoms`): a bare word only where that reader gives the atom
   * back, else a quoted string or the tagged form; `strings` by default.
   */
  readonly atoms?: AtomsDialect;
  /** Which remarks print (remarks.ts): all (`true`, the default), `comments` only (a people's view), or none. */
  readonly remarks?: PrintRemarks;
}

const close = (o: '(' | '[') => (o === '(' ? ')' : ']');

/** A record's or params' entries, `undefined` ones absent (as in JSON and the hash). */
const entries = (r: ValueRecord) => Object.keys(r).filter((k) => r[k] !== undefined);

/** `3000000` as `3,000,000`. */
const grouped = (n: number) => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ',');

function printer(
  head: number,
  places?: ColumnPlaces,
  atoms: AtomsDialect = 'strings',
  which: PrintRemarks = true,
  oneLine = false,
) {
  const declared = (container: object, key: string | number) => places?.get(container)?.has(key) ?? false;
  const atom = (v: Atom) => printAddressAtom(v, atoms);
  /** Remarks as parts: a `;` run, or a form `(@type "text" :key value … :$at anchor)`. */
  const remarkParts = (printed: readonly Printed[] | undefined): [null, Doc][] =>
    (printed ?? []).map((p) => [null, p.line && !oneLine ? { comment: p.remark.text! } : remarkForm(p)]);
  function remarkForm({ remark: r, explicit }: Printed): Doc {
    const parts: [string | null, Doc][] = [];
    if (r.text !== undefined) parts.push([null, JSON.stringify(r.text)]);
    // a remark's data has no language: its columns and atoms tagged
    for (const k of entries(r.data ?? {})) parts.push([k, valueDoc(r.data![k])]);
    if (explicit) parts.push([AtKey, anchorDoc(r.at)]);
    return { open: '(', head: `@${r.type}`, parts };
  }
  function anchorDoc(at: RemarkAnchor): Doc {
    if (typeof at === 'string') return JSON.stringify(at);
    if ('arg' in at) return { open: '(', parts: [['arg', String(at.arg)]] };
    const parts: [string, Doc][] = [['key', JSON.stringify(at.key)]];
    if (at.where) parts.push(['where', JSON.stringify(at.where)]);
    return { open: '(', parts };
  }
  function nodeDoc(node: Node): Doc {
    assertPrintable(node);
    const placed: Placed | undefined = placeRemarks(node, which);
    const parts: [string | null, Doc][] = [];
    // an id is read as a string in both dialects
    if (node.id !== undefined) parts.push([null, printAddressAtom(node.id)]);
    // a data form's leading values that are not forms go first, as an id does; its forms after the params, as children
    // do; the args keep their order either way; an arg's remarks before it
    const args = node.args ?? [];
    const arg = (i: number) => {
      parts.push(...remarkParts(placed?.args.get(i)));
      parts.push([null, valueDoc(args[i], declared(args, i))]);
    };
    let lead = 0;
    while (lead < args.length && !isNode(args[lead])) arg(lead++);
    for (const key of entries(node.params ?? {})) {
      parts.push(...remarkParts(placed?.keys.get(key)));
      parts.push([key, valueDoc(node.params![key], declared(node.params!, key))]);
    }
    if (node.custom && entries(node.custom).length) {
      const custom = node.custom;
      const inner: [string | null, Doc][] = [];
      for (const k of entries(custom)) {
        inner.push(...remarkParts(placed?.custom.get(k)));
        inner.push([k, valueDoc(custom[k], declared(custom, k))]);
      }
      assertKeys(custom);
      parts.push([CustomKey, { open: '(', parts: inner }]);
    }
    for (const child of node.children ?? []) parts.push([null, nodeDoc(child)]);
    for (let i = lead; i < args.length; i++) arg(i);
    parts.push(...remarkParts(placed?.tail));
    const form: Doc = { open: '(', head: node.kind, parts };
    return placed?.head.length ? { pre: remarkParts(placed.head).map(([, d]) => d), doc: form } : form;
  }

  const list = (items: readonly string[]): Doc => ({ open: '[', parts: items.map((x) => [null, x] as [null, Doc]) });

  /** A declared column a plain list, any other tagged; past the head, elided in a brace form the reader refuses. */
  function columnDoc(column: Column, plain: boolean): Doc {
    const type = columnType(column)!;
    const n = Math.min(column.length, head);
    const items: string[] = new Array(n);
    for (let i = 0; i < n; i++) items[i] = atom(column instanceof CategoryColumn ? column.get(i) : column[i]);
    if (column.length > head) return `{${type} × ${grouped(column.length)}:${items.map((x) => ` ${x}`).join('')} …}`;
    if (plain) return list(items);
    if (column instanceof CategoryColumn)
      return {
        open: '(',
        parts: [
          [ColumnKey, 'category'],
          ['dict', list(column.dict.map(atom))],
          ['codes', list(Array.from(column.codes, String))],
        ],
      };
    return {
      open: '(',
      parts: [
        [ColumnKey, type],
        ['values', list(items)],
      ],
    };
  }

  function valueDoc(v: Value, plain = false): Doc {
    // an address atom in a declared ref place: its text (bare, a canonical address), which normalization reads back as
    // the atom; elsewhere tagged under `strings`
    if (plain && isAddressAtom(v)) return atom(atoms === 'typed' ? v : v.text);
    if (v === null || typeof v !== 'object' || isAtomObject(v)) return atom(v as Atom);
    if (isColumn(v)) return columnDoc(v, plain);
    if (Array.isArray(v))
      return { open: '[', parts: v.map((x, i) => [null, valueDoc(x, declared(v, i))] as [null, Doc]) };
    if (isNode(v)) return nodeDoc(v);
    const r = v as ValueRecord;
    assertKeys(r);
    return { open: '(', parts: entries(r).map((k) => [k, valueDoc(r[k], declared(r, k))] as [string, Doc]) };
  }
  return { nodeDoc, valueDoc };
}

const keyText = (k: string) => (k === CustomKey || k === ColumnKey || k === AtKey ? `:${k}` : printKey(k));

/** One line; never asked of a doc holding a comment (`broken`), which ends its line. */
function flat(d: Doc): string {
  if (typeof d === 'string') return d;
  if ('comment' in d) return `; ${d.comment}`;
  if ('pre' in d) return [...d.pre, d.doc].map(flat).join(' ');
  const parts = d.parts.map(([k, v]) => (k === null ? flat(v) : `${keyText(k)} ${flat(v)}`));
  return `${d.open}${[...(d.head !== undefined ? [d.head] : []), ...parts].join(' ')}${close(d.open)}`;
}

const Broken = new WeakMap<object, boolean>();
/** Whether a doc holds a comment: it cannot print on one line. */
function broken(d: Doc): boolean {
  if (typeof d === 'string') return false;
  let b = Broken.get(d);
  if (b === undefined) {
    if ('comment' in d) b = true;
    else if ('pre' in d) b = d.pre.some(broken) || broken(d.doc);
    else b = d.parts.some(([, v]) => broken(v));
    Broken.set(d, b);
  }
  return b;
}

/**
 * One line when it fits. Else the head, the id and, when they all fit there, the keyword params on the first line;
 * then one argument a line, two spaces in from the form's column; a keyword whose value does not fit puts the value on
 * the next line, two spaces in from the keyword; a list of atoms fills its lines.
 */
function layout(d: Doc, column: number): string {
  if (typeof d === 'string') return d;
  if ('comment' in d) return commentLines(d.comment, column);
  const line = broken(d) ? undefined : flat(d);
  if (line !== undefined && column + line.length <= WIDTH) return line;
  if ('pre' in d) return [...d.pre, d.doc].map((x) => layout(x, column)).join(`\n${' '.repeat(column)}`);
  if (d.open === '[' && d.parts.every(([, v]) => typeof v === 'string')) return fill(d.parts, column);
  let out = d.open + (d.head ?? '');
  let k = 0;
  if (d.head !== undefined) {
    if (d.parts[0]?.[0] === null && typeof d.parts[0][1] === 'string') out += ` ${d.parts[k++][1]}`;
    let end = k;
    while (end < d.parts.length && d.parts[end][0] !== null) end++;
    const run = d.parts.slice(k, end);
    const params = run.map(([key, v]) => `${keyText(key!)} ${flat(v)}`);
    if (
      params.length &&
      !run.some(([, v]) => broken(v)) &&
      column + out.length + 1 + params.join(' ').length <= WIDTH
    ) {
      out += ` ${params.join(' ')}`;
      k = end;
    }
  }
  const inner = column + (d.head === undefined ? 1 : 2);
  for (; k < d.parts.length; k++) {
    const [key, v] = d.parts[k];
    const first = out.length === 1;
    const lead = key === null ? '' : `${keyText(key)} `;
    const text = broken(v) ? undefined : flat(v);
    let body: string;
    if (typeof v === 'string' || (text !== undefined && inner + lead.length + text.length <= WIDTH)) body = lead + text;
    else if (key === null) body = layout(v, inner);
    else body = `${lead.trimEnd()}\n${' '.repeat(inner + 2)}${layout(v, inner + 2)}`;
    out += first ? body : `\n${' '.repeat(inner)}${body}`;
  }
  // a comment last ends its line: the bracket goes on the next
  const last = d.parts[d.parts.length - 1]?.[1];
  const commented = typeof last === 'object' && 'comment' in last;
  return out + (commented ? `\n${' '.repeat(column)}` : '') + close(d.open);
}

function fill(parts: readonly [string | null, Doc][], column: number): string {
  const lines: string[] = [];
  let cur = '[';
  let at = column; // the column `cur` starts at: the list's own on its first line, 0 after (`cur` holds its indent)
  for (const [, v] of parts) {
    const t = v as string;
    if (cur !== '[' && at + cur.length + 1 + t.length > WIDTH) {
      lines.push(cur);
      cur = ' '.repeat(column + 1) + t;
      at = 0;
    } else cur += (cur === '[' ? '' : ' ') + t;
  }
  return [...lines, `${cur}]`].join('\n');
}

function printerFor(node: Node, options: PrintOptions, oneLine = false) {
  const places = options.language
    ? declaredColumnPlaces(options.language, node, { languages: options.languages })
    : undefined;
  return printer(options.head ?? 8, places, options.atoms, options.remarks ?? true, oneLine);
}

/** The tree's printing: `parseSexpr(printSexpr(x))` is `x` once normalized, unless a column was elided. */
export function printSexpr(node: Node, options: PrintOptions = {}): string {
  return layout(printerFor(node, options).nodeDoc(node), 0);
}

/**
 * A form of a spelling over the tree's (a patch's), laid out as the tree's forms are, from `column`: its head (a word),
 * then its arguments, each a positional value (`key` null) or a keyword's. The head is the caller's to check.
 */
export function printForm(
  head: string,
  args: readonly (readonly [string | null, Value])[],
  column = 0,
  options: PrintOptions = {},
): string {
  const { valueDoc } = printer(options.head ?? 8, undefined, options.atoms);
  return layout({ open: '(', head, parts: args.map(([k, v]) => [k, valueDoc(v)] as [string | null, Doc]) }, column);
}

/** The tree's printing on one line, however long: its comments as `(@comment "text")` forms. */
export function printSexprLine(node: Node, options: PrintOptions = {}): string {
  return flat(printerFor(node, options, true).nodeDoc(node));
}

/**
 * The S-expression codec: a printing for people that elides long columns (`head`), whose reader refuses them; it prints
 * and reads in one dialect (`atoms`, `strings` by default).
 */
export function sexprCodec(options: PrintOptions = {}): Codec<string> {
  return {
    id: 'sexpr',
    output: 'text',
    typedColumns: false,
    elides: true,
    encode: (node) => printSexpr(node, options),
    decode: (text: string, o: DecodeOptions = {}) => parseSexpr(text, { ...o, atoms: options.atoms }),
  };
}

export const SexprCodec = sexprCodec();
