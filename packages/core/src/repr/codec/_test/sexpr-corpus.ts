/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression reader's differential corpus: hand-written texts (every atom kind, remarks, data forms, operators,
// an error at every kind of place) and generated ones (random texts, the conformance trees in every printing, seeded
// mutations), and what the reader makes of each, serialized whole: per reading the tree as the JSON codec's text and
// the issues (code, offset, path, hint, message), and a hash of the forms `readForms` gives. The mutations' sources are
// the hand-written and random texts and the printings of trees named here, never the suite's order or count, so a tree
// added to the conformance suite moves no existing text: its printings are new texts, which the fixture appends.
// `sexpr-fixture.test.ts` compares the reader against the recorded fixture by text; a changed record is a change of the
// reader's rules, reviewed as one.

import { murmurHash3_32, PCG } from '../../../data/util/hash-functions.js';
import { JsonCodec } from '../../codecs/json/index.js';
import { type Form, parseSexpr, printSexpr, type ReadOptions, readForms } from '../../codecs/sexpr/index.js';
import { isAddressAtom, isBytes, isQuantity, isSym, MaxDepth, type Node } from '../../tree/index.js';
import { conformanceTrees } from '../index.js';

/** The data forms every reading is given: `expr` and `call` take values, as a language's data forms do. */
const DataForms: ReadonlySet<string> = new Set(['expr', 'call']);

/** The readings of a text: both dialects, remarks skipped and read. */
export const Readings: readonly { readonly name: string; readonly options: ReadOptions }[] = [
  { name: 'strings', options: { atoms: 'strings', dataForms: DataForms } },
  { name: 'typed', options: { atoms: 'typed', dataForms: DataForms } },
  { name: 'strings+remarks', options: { atoms: 'strings', dataForms: DataForms, remarks: true } },
  { name: 'typed+remarks', options: { atoms: 'typed', dataForms: DataForms, remarks: true } },
];

const Hand: readonly string[] = [
  // the empty text, white space, a byte order mark, line ends
  '',
  ' \t\r\n',
  '﻿(doc)',
  '﻿',
  '(doc)\r\n',
  '(doc\r\n  :a 1\r\n  (item x))',
  // every atom kind, bare and quoted
  '(x :a true :b false :c nil :d nan :e +inf :f -inf :g inf :h -nan)',
  '(x :a 0 :b -0 :c 1.5 :d -1e-7 :e 1e21 :f .5 :g +2 :h 1. :i 01 :j 1E5 :k 2e+3 :l 0.25e-2)',
  '(x :a 123n :b -5n :c 12345678901234567890n :d +5n :e 1.5n :f 0n)',
  '(x :a "text" :b "" :c "ä α ☃" :d "a \\"q\\" \\\\ \\n \\t \\u00e4" :e "line\nbreak" :f "tab\there" :g "crlf\r\nx")',
  '(x :a cytoplasm :b GO:0005737 :c 0x10 :d 94/A :e 94A :f #ff0000 :g HBA_HUMAN :h a.b :i é :j ☃)',
  '(x :a 7.1uM :b 2eV :c 94A :d 2kT/nm2 :e 1e5x :f -3nm :g .5A :h 2e5 :i 2e :j 0b1 :k 0o7 :l 1Å :m 2um3)',
  '(x :a 2u^2 :b 3m*s :c 4m.s :d 5m-1 :e 6m_1 :f 1/2 :g 1-2 :h 1+2 :i 1x2y :j -x :k +x :l .x :m x.)',
  '(x :a (:$sym a) :b (:$sym "a b") :c (:$sym "") :d (:$sym 1) :e (:$sym true) :f (:$sym "/a/b") :g (:$sym .))',
  '(x :a (:$q 7.1 uM) :b (:$q nan uM) :c (:$q +inf nm) :d (:$q -0 A) :e (:$q 2 "kT/nm2") :f (:$q 2 e5))',
  '(x :a (:$addr "/a/b") :b (:$addr "/") :c (:$addr ".") :d (:$addr "../c") :e (:$bytes "AQI=") :f (:$bytes ""))',
  '(x :a /data/p53 :b / :c /data/* :d /data/p53/(range :from 94 :to 292) :e /a/(b :c "d" :e [1 2]))',
  '(x :a . :b .. :c ./a :d ../c :e ../../c/x :f ./* :g ./a/(range :from 94 :to 292) :h .5 :i .x)',
  '(x :a /cell/(chain :id A :q (:$q 2 "kT/nm2") :s (:$sym a)) :b /x/(r :p "./a" :s . :t .. :u (:$sym .)))',
  '(x :a /data/p53/( range  :from 94 ) :b /a/b/ :c /a//b)',
  // lists, records, nodes as values, keywords
  '(x :a [] :b [1 [2 [3]]] :c () :d (:k 1 :l [a "b"]) :e (:k (:l (:m 1))) :f [(:a 1) (y z)] :g (y :p 1))',
  '(x :"p.ALB" 1 :"a b" 2 :"" 3 :_a 4 :a-b 5 :A1 6 :"\\u0041" 7)',
  '(x :1a 1)',
  '(x :-a 1)',
  '(x :a.b 1)',
  '(x : 1)',
  '(x :"unterminated 1)',
  '(x :"bad \\q" 1)',
  // nodes: kinds, ids, children, custom data
  '(doc d1 :title "T" (item a :n 1) (item b (sub c)) (item))',
  '(doc (ns:item a) (a.b:item b) (item-2 c) (item_3 d))',
  '(Doc)',
  '(doc (Item a))',
  '(doc (9item a))',
  '(doc (ns:Item a))',
  '(doc "quoted-id")',
  '(doc "bad id")',
  '(doc a.b+c-d_é9)',
  '(doc .a)',
  '(doc 12)',
  '(doc nil)',
  '(doc (item 1.5))',
  '(doc a b)',
  '(doc a :p 1 "loose")',
  '(doc :a 1 2)',
  '(doc :a)',
  '(doc :a :b 1)',
  '(doc :a 1 :a 2)',
  '(doc :kind 1)',
  '(doc :$x 1)',
  '(doc :__proto__ 1)',
  '(doc :$custom (:k 1 :l [1 2]) (item x :$custom (:z (:y 1))))',
  '(doc :$custom (:k 1) :$custom (:k 2))',
  '(doc :$custom [1 2])',
  '(doc :$custom 1)',
  '(doc :$custom (item x))',
  '(doc :$custom ())',
  '(doc :$custom (:$column int32 :values [1]))',
  '(doc :$custom (:$sym a))',
  '(doc :$custom (:k 1 2))',
  '("doc")',
  '(1)',
  '([doc])',
  '(:a 1)',
  '()',
  '[doc]',
  '"doc"',
  'doc',
  '(doc) (doc)',
  '(doc) 1',
  '(doc) ; after',
  // columns
  '(x :c (:$column int32 :values [1 2 3]) :d (:$column float64 :values [1.5 nan +inf -0]))',
  '(x :c (:$column uint8 :values []) :d (:$column float32 :values [0.1]) :e (:$column int8 :values [-1]))',
  '(x :c (:$column category :dict [a b] :codes [0 1 -1]) :d (:$column category :dict ["a b" c] :codes []))',
  '(x :c (:$column int33 :values [1]))',
  '(x :c (:$column int32 :values [1.5]))',
  '(x :c (:$column int32 :values [1] :extra 1))',
  '(x :c (:$column int32))',
  '(x :c (:$column category :dict [a] :codes [1]))',
  '(x :c (:$column category :dict [1] :codes [0]))',
  '(x :c (:$column int32 :values))',
  '(x :c {float32 × 3: 0.1 0.2 …})',
  '(x :c {int8})',
  '(x :c [float32 × 3])',
  // malformed tagged atoms
  '(x :a (:$sym))',
  '(x :a (:$sym a b))',
  '(x :a (:$sym [a]))',
  '(x :a (:$q 7.1))',
  '(x :a (:$q a uM))',
  '(x :a (:$q 1 "1u"))',
  '(x :a (:$addr "a//b"))',
  '(x :a (:$addr 1))',
  '(x :a (:$bytes "!!"))',
  '(x :a (:$bytes 1))',
  '(x :a (:$nope 1))',
  // data forms and operators
  '(doc :t (expr a 1 "s" [1 2] (:k 1) (item x) :p 2) (call f))',
  '(doc :t (> a b) :u (+ 1 (* 2 3)) :v (-> x y) :w (?) :x (!= a nil) :y (<= 1 2) :z (/ 4 2))',
  '(doc (> a b) (item x))',
  '(+ 1 2)',
  '(- a)',
  '(doc :t (= a :p 1 :p 2))',
  '(doc :t (expr a :$custom (:k 1) b))',
  '(doc :t (expr :p))',
  '(doc :t (>= /a/b ./c))',
  // remarks
  '; a comment\n(doc)',
  '; one\n; two\n  ; three\n(doc)\n; after\n',
  ';\n;no space\n;  two spaces\r\n(doc)',
  '(doc ; head\n  :a 1 ; after a\n  ; before b\n  :b 2\n  ; before item\n  (item x) ; tail\n)',
  '(doc :a ; between\n 1)',
  '(doc :a [1 ; in a list\n 2] :b (:k ; in a record\n 1))',
  '(doc (@note "text") (@note "t" :by "me" :n 1) (item x (@todo)))',
  '(doc :a 1 (@x :$at "head") (@y :$at "tail") (@z :$at (:key "a")) (@w :$at (:key "k" :where "custom")))',
  '(doc :t (> a (@r :$at (:arg 0)) b) :$custom (:k 1 (@c)))',
  '(@before) (doc) (@after "x")',
  '(doc (@x :$at "head" :$at "tail"))',
  '(doc (@Bad))',
  '(doc (@x :$at "middle"))',
  '(doc (@x "t" 1))',
  '(doc (@x :k))',
  '(doc (@ "t"))',
  '(doc (@x ; inner\n "t"))',
  '(doc (@x :k (@y)))',
  '(doc (item ; c\n x))',
  '(doc ; c\n (item x))',
  '(doc :t (expr ; c\n a (item y)))',
  '(doc :t (expr a ; c\n (item y)))',
  '(doc :$custom (; c\n :k 1))',
  '(doc :c (:$column int32 ; c\n :values [1]))',
  '(doc :a (:$sym ; c\n a))',
  '(doc :a [(item x) ; c\n (item y)])',
  // syntax errors at every kind of place
  '(',
  ')',
  '(doc',
  '(doc))',
  '(doc]',
  '[doc)',
  '(doc :a [1 2)',
  '(doc :a (1 2])',
  '(doc :a "unterminated)',
  '(doc :a "bad \\x escape")',
  '(doc :a "bad \\u12 escape")',
  '(doc :a "ctl \u0001 char")',
  '(doc :a {1})',
  '(doc :a })',
  '(doc :a 1, :b 2)',
  '(doc :a $x)',
  '(doc :a a$b)',
  '(doc :a a\u0000b)',
  '(doc :a a b)',
  '(doc :a a b)',
  '(doc :a /data/(range :from 1)',
  '(doc :a /data/(range :from "x)',
  '(doc :a /data/(range :from 1 :to (q 1)))',
  '(doc :a ./a/(range :from 1)',
  '(doc :a ./(r))',
  '(doc :a /(r :k))',
  '(doc :a /a/"b")',
  '(doc :a ../)',
  '(doc :a /a/../b)',
  '(doc :a /a/**)',
  '(doc :a /a/b(c))',
  '(doc :a 1)) (b)',
  '(doc :a 1) (',
  '(doc :a ; unterminated comment',
  '(doc (item x (sub y (leaf z :a [1 (:k "v" :l [2 3 "unterminated])]))))',
  `${'('.repeat(MaxDepth)}x${')'.repeat(MaxDepth)}`,
  `${'('.repeat(MaxDepth + 1)}x${')'.repeat(MaxDepth + 1)}`,
  `(doc :a ${'['.repeat(MaxDepth)}${']'.repeat(MaxDepth)})`,
];

/** Kinds, words and pieces the generated texts are drawn from. */
const Kinds = ['doc', 'item', 'ns:item', 'expr', 'call', '>', '+', '@note', 'Bad'];
const Words = ['a', '1', '-0', '1.5e3', 'nan', '+inf', '7n', 'nil', 'true', '7.1uM', '94A', '0x10', 'GO:1', 'é', '.5'];
const Pieces = ['"s"', '"a b"', '/a/b', './c', '..', '/d/(r :f 1)', '(:$sym a)', '(:$q 2 nm)', '(:$bytes "AQI=")'];
const Alphabet = ['(', ')', '[', ']', '{', '}', '"', ':', ';', '/', '\\', ' ', '\n', ',', 'a', '1', '-', '+', '.', 'e'];
const Snippets = [
  '(range :from 1)',
  '/data/p53',
  '"x"',
  ':$column',
  ':$custom',
  ':$at',
  'nan',
  '7n',
  '×',
  '(@r)',
  '; c\n',
];

/** A small random tree text: nodes, keyword params, values of every kind, remarks. */
function randomText(rng: PCG, depth = 0): string {
  const pick = <T>(xs: readonly T[]) => xs[rng.int() % xs.length];
  const value = (d: number): string => {
    const r = rng.int() % 10;
    if (r < 4 || d > 2) return pick(Words);
    if (r < 6) return pick(Pieces);
    if (r === 6) return `[${Array.from({ length: rng.int() % 4 }, () => value(d + 1)).join(' ')}]`;
    if (r === 7) return `(:k ${value(d + 1)} :l ${value(d + 1)})`;
    return randomText(rng, d + 1);
  };
  const parts = [pick(Kinds)];
  if (rng.int() % 2) parts.push(`n${rng.int() % 100}`);
  const n = rng.int() % 5;
  for (let i = 0; i < n; i++) {
    const r = rng.int() % 6;
    if (r < 3) parts.push(`:p${i} ${value(depth)}`);
    else if (r === 3) parts.push(value(depth));
    else if (r === 4) parts.push('; c\n');
    else if (depth < 3) parts.push(randomText(rng, depth + 1));
  }
  return `(${parts.join(' ')})`;
}

/** Seeded edits of a text: a character, a snippet in, a character out. */
function mutate(rng: PCG, text: string): string {
  const pick = <T>(xs: readonly T[]) => xs[rng.int() % xs.length];
  const edits = 1 + (rng.int() % 4);
  for (let e = 0; e < edits; e++) {
    const at = text.length ? rng.int() % (text.length + 1) : 0;
    const op = rng.int() % 3;
    if (op === 0) text = text.slice(0, at) + pick(Alphabet) + text.slice(at);
    else if (op === 1) text = text.slice(0, at) + pick(Snippets) + text.slice(at);
    else text = text.slice(0, at) + text.slice(at + 1);
  }
  return text;
}

/** A tree printed every way the printer prints: both dialects, the people's and the stored. */
function printingsOf(node: Node): string[] {
  const out: string[] = [];
  for (const atoms of ['strings', 'typed'] as const) {
    out.push(printSexpr(node, { atoms }));
    out.push(printSexpr(node, { atoms, head: Number.POSITIVE_INFINITY, remarks: true }));
  }
  return out;
}

/** The conformance trees whose printings are mutated, by name: a renamed or changed one is a change of the corpus. */
const MutatedTrees = [
  'every atom',
  'lists, records, slots and odd keys',
  'ids, custom data and extension kinds',
  'data forms',
  'operator forms, read with no language',
  'typed columns of every element type',
  'columns outside declared params: custom data, an any param, a NaN with a payload and a sign bit',
  'the atom objects at every value position',
  'definitions: a def with a hole, a use with arguments and overrides, exposed steps',
  'remarks at every anchor and place',
];

/**
 * The corpus, a fixed seed: the hand-written texts, random texts, mutations of both, mutations of the named trees'
 * printings, then every conformance tree's printings.
 */
export function corpus(): string[] {
  const rng = new PCG(0x5e1);
  const trees = conformanceTrees();
  const named = MutatedTrees.flatMap((name) => {
    const tree = trees.find((t) => t.name === name);
    if (!tree) throw new Error(`No conformance tree is named ${JSON.stringify(name)}`);
    return printingsOf(tree.node);
  });
  const random = Array.from({ length: 80 }, () => randomText(rng));
  const valid = [...Hand.filter((t) => t.length < 400), ...random];
  const mutated = Array.from({ length: 160 }, (_, k) => mutate(rng, valid[k % valid.length]));
  const printedMutated = named.map((text) => mutate(rng, text));
  const printed = trees.flatMap((t) => printingsOf(t.node));
  return [...Hand, ...random, ...mutated, ...printedMutated, ...printed];
}

/** The texts of the medium sweep: `count` random texts and mutations of them, from a seed of their own. */
export function sweep(count: number): string[] {
  const rng = new PCG(0x5e2);
  const out: string[] = [];
  for (let k = 0; k < count; k++) {
    const text = randomText(rng);
    out.push(k % 3 ? mutate(rng, text) : text);
  }
  return out;
}

/** An atom or a value as JSON: the numbers JSON lacks, bigints and atom objects tagged. */
function plain(v: unknown): unknown {
  if (typeof v === 'number')
    return Number.isNaN(v) || !Number.isFinite(v) || Object.is(v, -0)
      ? { $num: String(Object.is(v, -0) ? '-0' : v) }
      : v;
  if (typeof v === 'bigint') return { $bigint: String(v) };
  if (isSym(v)) return { $sym: v.name };
  if (isQuantity(v)) return { $q: [plain(v.value), v.unit] };
  if (isAddressAtom(v)) return { $addr: v.text };
  if (isBytes(v)) return { $bytes: Array.from(v.data) };
  return v;
}

/** A form as JSON, whole: its kind, offset, atom and word flags, items. */
function formJson(f: Form): unknown {
  switch (f.t) {
    case 'list':
    case 'vector':
      return [f.t, f.start, f.items.map(formJson)];
    case 'atom':
      return f.text === undefined
        ? ['atom', f.start, plain(f.value), f.word]
        : ['atom', f.start, plain(f.value), f.word, f.text];
    case 'keyword':
      return ['keyword', f.start, f.name];
    case 'comment':
      return ['comment', f.start, f.text];
  }
}

/** A hash of a JSON value's text, as 8 hex digits. */
export const hashOf = (v: unknown): string => murmurHash3_32(JSON.stringify(v), 0x5e1).toString(16).padStart(8, '0');

/**
 * What one reading makes of a text: the tree as the JSON codec's text, or none; the issues whole; the forms
 * `readForms` gives (each with its offset, atom and word flags) by a hash of them, which keeps the fixture small.
 */
export function readingOf(text: string, options: ReadOptions): unknown {
  const decoded = parseSexpr(text, options);
  const forms = readForms(text, options);
  const tree = decoded.node ? JsonCodec.encode(decoded.node as Node) : null;
  return { tree, issues: decoded.issues, forms: hashOf(forms.forms.map(formJson)), formIssues: forms.issues };
}

/**
 * A text's record: every reading's, a reading equal to the one before it as `"="` (the dialects and remarks agree on
 * most texts, and the fixture stays small).
 */
export function recordOf(text: string): unknown[] {
  const out: unknown[] = [];
  let last = '';
  for (const { options } of Readings) {
    const json = JSON.stringify(readingOf(text, options));
    out.push(json === last ? '=' : JSON.parse(json));
    last = json;
  }
  return out;
}
