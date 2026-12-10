/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression reader (_spec/codecs.md "Codecs"; the grammar is sexpr.ts's): text to forms, forms to the
// tree. Remarks are read only when asked (`ReadOptions.remarks`), else skipped, the `;` comments and the `(@…)`
// forms alike.

import { CodecIssues, type Decoded } from '../../codec/codec.js';
import { addressAtomOf, readTaggedAtom, type TaggedItem } from '../../tree/address.js';
import { DelimiterCodes, TaggedAtomKeys } from '../../tree/atoms.js';
import { isQuantity, isSym } from '../../tree/values.js';
import { AtKey } from './remarks.js';
import {
  addressWordEnd,
  type Atom,
  type AtomsDialect,
  type Column,
  type ColumnType,
  ColumnTypes,
  categoryFromCodes,
  IdHint,
  IdPattern,
  type Issue,
  isOperatorKind,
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
  isRelativeWord,
  parseAddressIn,
  printPattern,
  readQuoted,
  readWord,
  type Remark,
  type RemarkAnchor,
  TreeIssues,
  type TreePath,
  toColumn,
  type Value,
} from '../../tree/index.js';

/**
 * The delimiters' table (tree/atoms.ts), held here: the word loop reads it a character, and a module-local binding is a
 * plain load wherever the module runs (a loader may reach an imported binding through its namespace object each use).
 */
const Delimiters = DelimiterCodes;
// the imported names the reader calls a word or a node, bound here likewise
const wordAtom = readWord;
const quoted = readQuoted;
const isSymbol = isSym;
const isQuantityAtom = isQuantity;
const isOperator = isOperatorKind;
const isReserved = isReservedKey;
const KindWord = KindPattern;
const IdWord = IdPattern;

/** The char codes the reader branches on. */
const TabCode = 9;
const LFCode = 10;
const CRCode = 13;
const SpaceCode = 32;
const QuoteCode = 34;
const OpenParenCode = 40;
const CloseParenCode = 41;
const CommaCode = 44;
const DotCode = 46;
const SlashCode = 47;
const ColonCode = 58;
const SemicolonCode = 59;
const OpenBracketCode = 91;
const CloseBracketCode = 93;
const OpenBraceCode = 123;
const CloseBraceCode = 125;

/** The keyword custom data is spelled under: `$` keeps it apart from every param. */
export const CustomKey = '$custom';
/** The keyword a tagged column is spelled with: `(:$column int32 :values [1 2])`. */
export const ColumnKey = '$column';
/** An elided column's opening, a brace form no value reads as (braces are reserved): `{float32 × `. */
const ELIDED = new RegExp(`^\\{(${ColumnTypes.join('|')}) ×`);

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
    // one pass over char codes (a table for the delimiters), the character itself only for a message
    const c = text.charCodeAt(i);
    if (c === SpaceCode || c === TabCode || c === CRCode || c === LFCode) i++;
    else if (c === SemicolonCode && !remarks) while (i < end && text.charCodeAt(i) !== LFCode) i++;
    else if (c === SemicolonCode) {
      // a run of `;` lines on adjacent lines is one comment: `; ` (or `;`) off each line, the lines joined
      const from = i;
      const lines: string[] = [];
      for (;;) {
        let j = i + 1;
        while (j < end && text.charCodeAt(j) !== LFCode) j++;
        let line = text.slice(i + 1, j);
        if (line.endsWith('\r')) line = line.slice(0, -1);
        lines.push(line.startsWith(' ') ? line.slice(1) : line);
        i = j;
        let k = i + 1;
        while (k < end && (text.charCodeAt(k) === SpaceCode || text.charCodeAt(k) === TabCode)) k++;
        if (i >= end || k >= end || text.charCodeAt(k) !== SemicolonCode) break;
        i = k;
      }
      push({ t: 'comment', text: lines.join('\n'), start: from });
    } else if (c === OpenParenCode || c === OpenBracketCode) {
      if (stack.length === MaxDepth)
        return fail(`Nested deeper than ${MaxDepth} levels`, i, undefined, 'repr.tree.depth_exceeded');
      stack.push({ t: c === OpenParenCode ? 'list' : 'vector', items: [], start: i++ });
    } else if (c === CloseParenCode || c === CloseBracketCode) {
      const ch = text[i];
      const open = stack.pop();
      if (!open) return fail(`Unexpected ${ch}`, i);
      if ((open.t === 'list') !== (c === CloseParenCode))
        return fail(`${ch} closes the ${open.t} opened at ${open.start}`, i);
      // a remark form is skipped where remarks are not read, as a `;` comment is
      if (remarks || !isRemarkForm(open)) push(open);
      i++;
    } else if (c === OpenBraceCode && ELIDED.test(text.slice(i, i + 16)))
      return fail('An elided column', i, CodecIssues.codes['repr.codec.sexpr.elided'].hint, 'repr.codec.sexpr.elided');
    // reserved: never in a word, so a later spelling may use them
    else if (c === OpenBraceCode || c === CloseBraceCode || c === CommaCode)
      return fail(`${text[i]} is reserved`, i, 'quote a string that holds it');
    else if (c === QuoteCode) {
      const s = quoted(text, i, end);
      if (!s) return fail('An unterminated or malformed string', i);
      push({ t: 'atom', value: s[0], word: false, start: i });
      i = s[1];
    } else if (c === ColonCode && text.charCodeAt(i + 1) === QuoteCode) {
      const s = quoted(text, i + 1, end);
      if (!s) return fail('An unterminated or malformed keyword', i);
      push({ t: 'keyword', name: s[0], start: i });
      i = s[1];
    } else if (c === DotCode && isRelativeWord(text.slice(i, addressWordEnd(text, i, end)))) {
      // a relative address (the word rule): read as `/a/b` is, a string under `strings`, an atom under `typed`
      const close = addressWordEnd(text, i, end);
      if (close < 0) return fail('An unclosed or malformed query form in an address', i);
      const { pattern, issues } = parseAddressIn(text, i, close, 0, atoms, true);
      if (!pattern) return { forms: top, error: issues[0] };
      const canonical = printPattern(pattern);
      const value = atoms === 'typed' ? addressAtomOf(pattern) : canonical;
      push({ t: 'atom', value, word: true, text: canonical, start: i });
      i = close;
    } else if (c === SlashCode) {
      // an address (tree/address.ts): a word through balanced query forms, `/data/p53/(range :from 94 :to 292)`
      const close = addressWordEnd(text, i, end);
      if (close < 0) return fail('An unclosed or malformed query form in an address', i);
      const { pattern, issues } = parseAddressIn(text, i, close, 0, atoms);
      if (!pattern) return { forms: top, error: issues[0] };
      const canonical = printPattern(pattern);
      // under `typed` an address atom; the forms' words read in the dialect either way
      const value = atoms === 'typed' ? addressAtomOf(pattern) : canonical;
      push({ t: 'atom', value, word: true, text: canonical, start: i });
      i = close;
    } else {
      const from = i;
      for (; i < end; i++) {
        const k = text.charCodeAt(i);
        if (k < 128 && Delimiters[k] === 1) break;
      }
      const raw = text.slice(from, i);
      if (c === ColonCode) {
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
      const atom = wordAtom(raw, atoms);
      if (atom === undefined) return fail('Not a word', from, 'quote it for a string');
      // written bare: a string under `strings`; under `typed` the same words read as a symbol or a quantity
      const word = atoms === 'strings' ? typeof atom === 'string' : isSymbol(atom) || isQuantityAtom(atom);
      push({ t: 'atom', value: atom, word, text: raw, start: from });
    }
  }
  if (stack.length) return fail(`An unclosed ${stack[stack.length - 1].t}`, stack[stack.length - 1].start);
  return { forms: top };
}

/**
 * A form as the reader reads it, before it is a tree: a list `( … )`, a vector `[ … ]`, an atom (`word`:
 * written bare) or a keyword, each with its offset. For spellings over the tree's own (a patch's positional
 * arguments): they read their forms here and their values through `formToValue`, so atoms, nodes and issues are the
 * tree's.
 */
export type Form = SNode;

/** How a reader reads forms: which kinds are data forms, which leave their id implied, and the dialect of its words. */
export interface ReadOptions {
  /**
   * Kinds whose positional items are values (`args`), not an id and children (a language's `dataFormsOf`); joined with
   * the operator kinds (`OperatorKinds`), which are data forms with no language.
   */
  readonly dataForms?: ReadonlySet<string>;
  /**
   * Kinds whose id is their head where none is written (a language's `idIsHeadOf`, `KindSpec.idIsHead`): `(cell …)` of
   * such a kind reads as the node of id `cell`. Never a data form's (it has no id).
   */
  readonly idIsHead?: ReadonlySet<string>;
  /**
   * How a bare word reads (tree/atoms.ts): `strings` (the default) a string, `typed` a symbol or a quantity, an address
   * an address atom. A kind, an id and a keyword are strings in both; the tagged forms read the same in both.
   */
  readonly atoms?: AtomsDialect;
  /**
   * Read remarks (default false: skipped): a run of `;` lines as a comment remark, a `(@type …)` form as
   * written, each at the anchor its place gives (a comment before a child or a slot's node is its head, before a
   * keyword that key's, before a data form's positional value that arg's, before the closing bracket the tail) or its
   * `:$at` says.
   */
  readonly remarks?: boolean;
}

const None: ReadonlySet<string> = new Set();
/** The kinds the reader is told of, as its walk passes them down. */
const headsOf = (options: ReadOptions): DataForms => ({
  forms: options.dataForms ?? None,
  idIsHead: options.idIsHead ?? None,
});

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
  const value = toValue(form, path, issues, headsOf(options));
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
  const data = headsOf(options);
  const remarks = (xs: SNode[]) => withRemarks(xs, [], issues, data, () => {});
  const node = toNode(forms[0], [], issues, data, remarks(head), remarks(tail), true);
  return issues.length ? { issues } : { node, issues };
}

/** The kinds a reader is told of: the data forms (`dataForms`) and those whose id is their head (`idIsHead`). */
interface DataForms {
  readonly forms: ReadonlySet<string>;
  readonly idIsHead: ReadonlySet<string>;
}

/**
 * Whether a kind is a data form (its items values, `args`, never an id and children): one of the caller's `dataForms`
 * or an operator, which every reader takes with no language. The one predicate of every reader site (_spec/codecs.md
 * "Codecs").
 */
const isDataForm = (data: DataForms, kind: string): boolean => data.forms.has(kind) || isOperator(kind);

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

/**
 * A comment run, or a remark form `(@type "text"? :key value … :$at anchor?)` and the comments inside it
 * (after it, at its anchor: remarks do not nest); none when malformed (an issue says why).
 */
function remarkOf(s: SNode, path: TreePath, issues: Issue[], data: DataForms): Pending[] {
  if (s.t === 'comment') return [{ type: 'comment', text: s.text }];
  if (s.t !== 'list') return [];
  const head = s.items[0] as Extract<SNode, { t: 'atom' }>;
  const type = head.text!.slice(1);
  const bad = (message: string, at: number) => {
    issues.push(issue('repr.codec.sexpr.shape', message, at, path, '(@type "text" :key value …)'));
    return [];
  };
  if (!KindWord.test(type)) return bad('A remark form opens with @ and its type, a word', head.start);
  // the remarks inside the form, at its own level and inside its values
  const inner: Pending[] = [];
  const hoist = (r: Pending) => inner.push(r);
  const items: SNode[] = [];
  for (const x of s.items.slice(1)) {
    if (isRemarkItem(x)) inner.push(...remarkOf(x, path, issues, data));
    else items.push(x);
  }
  let k = 0;
  let text: string | undefined;
  const x = items[0];
  if (x?.t === 'atom' && !x.word && typeof x.value === 'string') {
    text = x.value;
    k = 1;
  }
  const rest: SNode[] = [];
  let at: RemarkAnchor | undefined;
  for (let i = k; i < items.length; i++) {
    const item = items[i];
    if (item.t !== 'keyword' || item.name !== AtKey) {
      rest.push(item);
      continue;
    }
    if (at) return bad('A remark form says its anchor once', item.start);
    at = items[i + 1] && readAnchor(items[++i], data, hoist);
    if (!at) return bad('`:$at` is head, tail, (:key "k" :where "custom") or (:arg 0)', item.start);
  }
  let malformed = false;
  const fields = pairs(
    rest,
    [...path, 'data'],
    issues,
    data,
    (_, offset) => {
      malformed = true;
      bad('A remark form holds its text, then keyword pairs', offset);
    },
    undefined,
    hoist,
  );
  if (malformed) return [];
  const remark: { -readonly [K in keyof Pending]: Pending[K] } = { type };
  if (text !== undefined) remark.text = text;
  if (fields && Object.keys(fields).length) remark.data = fields;
  if (at) remark.at = at;
  return [remark, ...inner.map((r) => (at && !r.at ? { ...r, at } : r))];
}

/** An anchor as `:$at` spells it: `"head"`, `"tail"`, `(:key "k")`, `(:key "k" :where "custom")`, `(:arg 0)`. */
function readAnchor(s: SNode, data: DataForms, hoist: (r: Pending) => void): RemarkAnchor | undefined {
  const v = named(toValue(s, [], [], data, hoist));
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
    pending.push(...remarkOf(s, path, issues, data));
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
  /** The tree's own nodes, the root and its children down: where an id may be implied, never in a value. */
  spine = false,
): Node {
  const [kindForm, ...items] = s.items;
  if (kindForm?.t !== 'atom' || !kindForm.word) {
    issues.push(
      issue('repr.codec.sexpr.shape', 'A node opens with its kind, a word', kindForm?.start ?? s.start, path),
    );
    return { kind: '' };
  }
  // the head token's canonical text is the kind (`/` an address token's, `+` a word's), in both dialects
  const kind = kindForm.text ?? (kindForm.value as string);
  const dataForm = isDataForm(data, kind);
  if (!KindWord.test(kind) && !isOperator(kind))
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
  if (lead > 0 && rest[lead].t === 'atom' && !dataForm) {
    for (const x of rest.slice(0, lead)) {
      for (const r of remarkOf(x, path, issues, data)) place(r, 'head');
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
  if (dataForm) {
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
    if (typeof id !== 'string' || !IdWord.test(id))
      issues.push(issue('repr.tree.node.id', 'Not an id', at.start, [...path, 'id'], IdHint));
    else node.id = id;
    k = 1;
  } else if (spine && data.idIsHead.has(kind) && IdWord.test(kind)) {
    // an implied id: the head read back as the id, on the tree's own nodes only (_spec/codecs.md "Codecs", An implied id)
    node.id = kind;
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
        node.children.push(toNode(child, [...path, 'children', node.children.length], issues, data, head, [], spine));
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
      pending.push(...remarkOf(s, path, issues, data));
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
      before.push(...remarkOf(items[j], path, issues, data));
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
    if (isReserved(s.name))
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
    if (first?.t === 'keyword' && (first.name === ColumnKey || TaggedAtomKeys.has(first.name))) {
      // a tagged form's remarks are the key's or arg's holding it, as inside a list
      const items: SNode[] = [];
      for (const x of s.items) {
        if (!isRemarkItem(x)) items.push(x);
        else for (const r of remarkOf(x, path, issues, data)) hoist?.(r);
      }
      return first.name === ColumnKey
        ? taggedColumn(items, s.start, path, issues, data, hoist)
        : taggedAtom(first.name, items, s.start, path, issues);
    }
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
function taggedAtom(tag: string, forms: readonly SNode[], at: number, path: TreePath, issues: Issue[]): Value {
  const items: TaggedItem[] = [];
  for (const x of forms.slice(1)) {
    if (x.t !== 'atom') break;
    items.push(
      x.text !== undefined ? { t: 'word', text: x.text, value: x.value } : { t: 'string', value: x.value as string },
    );
  }
  const atom = items.length === forms.length - 1 ? readTaggedAtom(tag, items) : undefined;
  if (atom !== undefined) return atom;
  issues.push(issue('repr.tree.value.tag', 'A malformed tagged atom', at, path, '(:$sym a), (:$q 2 uM)'));
  return null;
}

/** A word's name under either dialect: a symbol read where a string is meant (a column's type, a category's entry). */
const named = (v: Value) => (isSymbol(v) ? v.name : v);

/**
 * A tagged column, `(:$column int32 :values [1 2])` or `(:$column category :dict [a b] :codes [0 1 -1])`, typed here;
 * one that does not read is `repr.tree.value.tag`.
 */
function taggedColumn(
  items: readonly SNode[],
  at: number,
  path: TreePath,
  issues: Issue[],
  data: DataForms,
  hoist?: (r: Pending) => void,
): Value {
  const fields: Record<string, Value> = {};
  for (let i = 0; i + 1 < items.length; i += 2) {
    const k = items[i];
    if (k.t !== 'keyword') break;
    fields[k.name] = toValue(items[i + 1], path, issues, data, hoist);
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
