/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression printer (_spec/codecs.md "Codecs"; the grammar is sexpr.ts's): a tree to a layout spec (`Doc`), laid
// out one line when it fits in the width, else one argument a line. Remarks (remarks.ts) print unless `remarks: false`.

import type { Fields, Language, ParamType } from '../../schema/index.js';
import { float32Text } from '../../../util/number.js';
import { placeType, plainAt } from '../../schema/normalize.js';
import { slotLanguage } from '../../schema/ops.js';
import { isAddressAtom, isAtomObject } from '../../tree/values.js';
import { type KeyOrder, orderedKeys } from './order.js';
import { ColumnKey, CustomKey } from './read.js';
import { AtKey, commentLines, type PrintRemarks, type Placed, type Printed, placeRemarks } from './remarks.js';
import {
  assertKeys,
  assertPrintable,
  type Atom,
  type AtomsDialect,
  CategoryColumn,
  type Column,
  columnType,
  isColumn,
  isNode,
  isWholePastExact,
  type Node,
  own,
  printAddressAtom,
  printKey,
  type RemarkAnchor,
  type Value,
  type ValueRecord,
} from '../../tree/index.js';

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
   * The language whose declared column params print as plain lists, whose declared plain `ref` params print an
   * address atom bare, and whose `idIsHead` kinds leave an id equal to their head unwritten; every other column is
   * tagged (`(:$column int32 :values [1 2])`), every other address atom tagged under `strings` (`(:$addr "/a")`).
   * Without one, every column and (under `strings`) every address atom is tagged, and every id written.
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
  /**
   * The order of keys (order.ts): as each record holds them (`held`, the default), or `declared`, the canonical
   * printing: a node's params in its kind's declared order (by `language`), a declared record's fields and a table's
   * columns likewise, every key nothing declares after them, sorted. Equal trees of one language then print alike.
   */
  readonly order?: KeyOrder;
}

const close = (o: '(' | '[') => (o === '(' ? ')' : ']');

/** `3000000` as `3,000,000`. */
const grouped = (n: number) => String(n).replace(/\B(?=(\d{3})+(?!\d))/g, ',');

/**
 * A float32 column's word: NaN, the infinities and 0 as every number's, else its shortest text (`float32Text`), printed
 * as a number's is (a whole one past the exact range with an exponent).
 */
const float32Word = (v: number) =>
  !Number.isFinite(v) || v === 0
    ? printAddressAtom(v)
    : isWholePastExact(v)
      ? Number(float32Text(v)).toExponential()
      : float32Text(v);

/** How the printer prints: its options resolved. */
interface Printing {
  readonly head: number;
  readonly atoms: AtomsDialect;
  readonly which: PrintRemarks;
  readonly oneLine: boolean;
  readonly order: KeyOrder;
  /** The languages slots name, the printer's own included; none without a language. */
  readonly resolve: (id: string) => Language | undefined;
}

/**
 * The printer. Each value is printed with the type its place declares (none in an untyped place: custom data, an `any`,
 * an undeclared param or arg, a remark's data, everything without a language), passed down as it walks, so a record's
 * keys print in the order its place declares, never by the object: a record shared by two places prints as two equal
 * copies would. A column or an address atom prints plain by the type of its place too (`plainAt`, Codecs, Where a
 * column is plain and where tagged): one object at a declared place and at an untyped one prints plain and tagged.
 */
function printer({ head, atoms, which, oneLine, order, resolve }: Printing) {
  const atom = (v: Atom) => printAddressAtom(v, atoms);
  /** Remarks as parts: a `;` run, or a form `(@type "text" :key value … :$at anchor)`. */
  const remarkParts = (printed: readonly Printed[] | undefined): [null, Doc][] =>
    (printed ?? []).map((p) => [null, p.line && !oneLine ? { comment: p.remark.text! } : remarkForm(p)]);
  function remarkForm({ remark: r, explicit }: Printed): Doc {
    const parts: [string | null, Doc][] = [];
    if (r.text !== undefined) parts.push([null, JSON.stringify(r.text)]);
    // a remark's data has no language: its columns and atoms tagged
    for (const k of orderedKeys(order, r.data ?? {})) parts.push([k, valueDoc(r.data![k])]);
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
  /**
   * A node, in `lang` when its place says (a child its parent's; a slot's node the slot's language); `spine` on the
   * tree's own nodes (the root and its children down), the only place an id is left implied.
   */
  function nodeDoc(node: Node, lang?: Language, spine = false): Doc {
    assertPrintable(node);
    const spec = lang ? own(lang.kinds, node.kind) : undefined;
    const placed: Placed | undefined = placeRemarks(node, which);
    const parts: [string | null, Doc][] = [];
    // an id is read as a string in both dialects; one the printer's language leaves implied by the head is not written
    // on the tree's own nodes, and such a node with none has no spelling there (_spec/codecs.md "Codecs", An implied
    // id); a node held as a value (a slot's, custom data's, a remark's) writes its id, and its reader gives none
    const impliedId = spine && !!spec?.idIsHead;
    if (impliedId && node.id === undefined)
      throw new Error(`A node of kind ${node.kind}, whose id is its head, has no id: it would read back with one`);
    if (node.id !== undefined && !(impliedId && node.id === node.kind)) parts.push([null, printAddressAtom(node.id)]);
    // a data form's leading values that are not forms go first, as an id does; its forms after the params, as children
    // do; the args keep their order either way; an arg's remarks before it
    const args = node.args ?? [];
    const argTypes = spec?.data?.args ?? [];
    const arg = (i: number) => {
      parts.push(...remarkParts(placed?.args.get(i)));
      parts.push([null, valueDoc(args[i], argTypes[Math.min(i, argTypes.length - 1)])]);
    };
    let lead = 0;
    while (lead < args.length && !isNode(args[lead])) arg(lead++);
    const params = node.params ?? {};
    for (const key of orderedKeys(order, params, spec?.params)) {
      parts.push(...remarkParts(placed?.keys.get(key)));
      const type = spec?.params ? own(spec.params, key) : undefined;
      parts.push([key, valueDoc(params[key], type)]);
    }
    const custom = node.custom ?? {};
    const customKeys = orderedKeys(order, custom);
    if (customKeys.length) {
      const inner: [string | null, Doc][] = [];
      for (const k of customKeys) {
        inner.push(...remarkParts(placed?.custom.get(k)));
        inner.push([k, valueDoc(custom[k])]);
      }
      assertKeys(custom);
      parts.push([CustomKey, { open: '(', parts: inner }]);
    }
    // an extension kind's children are still the language's
    for (const child of node.children ?? []) parts.push([null, nodeDoc(child, lang, spine)]);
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
    // a float32 element by its own shortest text (a float64's is JavaScript's): the float64 that holds it would print
    // up to 17 digits
    if (column instanceof Float32Array) for (let i = 0; i < n; i++) items[i] = float32Word(column[i]);
    else for (let i = 0; i < n; i++) items[i] = atom(column instanceof CategoryColumn ? column.get(i) : column[i]);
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

  /** A value in a place declaring `type` (none: an untyped place), plain where that type reads it back typed. */
  function valueDoc(v: Value, type?: ParamType): Doc {
    const plain = !!type && plainAt(type, v, resolve);
    // an address atom in a declared ref place: its text (bare, a canonical address), which normalization reads back as
    // the atom; elsewhere tagged under `strings`
    if (plain && isAddressAtom(v)) return atom(atoms === 'typed' ? v : v.text);
    if (v === null || typeof v !== 'object' || isAtomObject(v)) return atom(v as Atom);
    if (isColumn(v)) return columnDoc(v, plain);
    const t = placeType(type, v, resolve);
    if (Array.isArray(v)) {
      const of = t?.type === 'list' ? t.of : undefined;
      return { open: '[', parts: v.map((x) => [null, valueDoc(x, of)] as [null, Doc]) };
    }
    if (isNode(v)) return nodeDoc(v, t?.type === 'node' ? resolve(t.language) : undefined);
    const r = v as ValueRecord;
    assertKeys(r);
    const fields: Fields | undefined = t?.type === 'record' ? t.fields : t?.type === 'table' ? t.columns : undefined;
    const of = t?.type === 'map' ? t.of : undefined;
    return {
      open: '(',
      parts: orderedKeys(order, r, fields).map(
        (k) => [k, valueDoc(r[k], fields ? own(fields, k) : of)] as [string, Doc],
      ),
    };
  }
  return { nodeDoc, valueDoc };
}

const keyText = (k: string) => (k === CustomKey || k === ColumnKey || k === AtKey ? `:${k}` : printKey(k));

/** One line; never asked of a doc holding a comment (`broken`), which ends its line. */
function flat(d: Doc): string {
  return typeof d === 'string' ? d : flatTo(d, '');
}

/** `s` then `d` on one line: appended in one walk, so a doc's text costs its length, never its depth. */
function flatTo(d: Doc, s: string): string {
  if (typeof d === 'string') return s + d;
  if ('comment' in d) return `${s}; ${d.comment}`;
  if ('pre' in d) {
    for (const x of d.pre) s = `${flatTo(x, s)} `;
    return flatTo(d.doc, s);
  }
  s += d.open;
  let first = true;
  if (d.head !== undefined) {
    s += d.head;
    first = false;
  }
  for (const [k, v] of d.parts) {
    if (!first) s += ' ';
    first = false;
    if (k !== null) s += `${keyText(k)} `;
    s = flatTo(v, s);
  }
  return s + close(d.open);
}

const Widths = new WeakMap<object, number>();
/** `flat(d).length`, measured once a doc and never built: the layout compares widths, then builds what fits. */
function width(d: Doc): number {
  if (typeof d === 'string') return d.length;
  let w = Widths.get(d);
  if (w === undefined) {
    if ('comment' in d) w = 2 + d.comment.length;
    else if ('pre' in d) {
      w = d.pre.length + width(d.doc);
      for (const x of d.pre) w += width(x);
    } else {
      let items = d.head !== undefined ? 1 : 0;
      w = 2 + (d.head?.length ?? 0);
      for (const [k, v] of d.parts) {
        w += (k === null ? 0 : keyText(k).length + 1) + width(v);
        items++;
      }
      if (items > 1) w += items - 1;
    }
    Widths.set(d, w);
  }
  return w;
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
  if (!broken(d) && column + width(d) <= WIDTH) return flat(d);
  if ('pre' in d) return [...d.pre, d.doc].map((x) => layout(x, column)).join(`\n${' '.repeat(column)}`);
  if (d.open === '[' && d.parts.every(([, v]) => typeof v === 'string')) return fill(d.parts, column);
  let out = d.open + (d.head ?? '');
  let k = 0;
  if (d.head !== undefined) {
    if (d.parts[0]?.[0] === null && typeof d.parts[0][1] === 'string') out += ` ${d.parts[k++][1]}`;
    let end = k;
    while (end < d.parts.length && d.parts[end][0] !== null) end++;
    // the run's width, `params.join(' ')`'s, measured before any of it is built
    let run = end - k - 1;
    let unbroken = true;
    for (let i = k; i < end; i++) {
      const [key, v] = d.parts[i];
      run += keyText(key!).length + 1 + width(v);
      if (broken(v)) unbroken = false;
    }
    if (end > k && unbroken && column + out.length + 1 + run <= WIDTH) {
      for (let i = k; i < end; i++) out = flatTo(d.parts[i][1], `${out} ${keyText(d.parts[i][0]!)} `);
      k = end;
    }
  }
  const inner = column + (d.head === undefined ? 1 : 2);
  for (; k < d.parts.length; k++) {
    const [key, v] = d.parts[k];
    const first = out.length === 1;
    const lead = key === null ? '' : `${keyText(key)} `;
    let body: string;
    if (typeof v === 'string' || (!broken(v) && inner + lead.length + width(v) <= WIDTH)) body = flatTo(v, lead);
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

function printing(options: PrintOptions, oneLine = false): Printing {
  const { language, languages } = options;
  return {
    head: options.head ?? 8,
    atoms: options.atoms ?? 'strings',
    which: options.remarks ?? true,
    oneLine,
    order: options.order ?? 'held',
    // a use's override patch language (`<id>.override`) with no registration, as normalization resolves it
    resolve: (id) => slotLanguage(id, language, languages),
  };
}

/** The tree's printing: `parseSexpr(printSexpr(x))` is `x` once normalized, unless a column was elided. */
export function printSexpr(node: Node, options: PrintOptions = {}): string {
  return layout(printer(printing(options)).nodeDoc(node, options.language, true), 0);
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
  // no language: a patch's values are printed as in an untyped place
  const { valueDoc } = printer(printing({ ...options, language: undefined }));
  return layout({ open: '(', head, parts: args.map(([k, v]) => [k, valueDoc(v)] as [string | null, Doc]) }, column);
}

/** The tree's printing on one line, however long: its comments as `(@comment "text")` forms. */
export function printSexprLine(node: Node, options: PrintOptions = {}): string {
  return flat(printer(printing(options, true)).nodeDoc(node, options.language, true));
}
