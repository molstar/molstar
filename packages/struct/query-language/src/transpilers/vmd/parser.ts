/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Panagiotis Tourlas <panagiot_tourlov@hotmail.com>
 * @author Koya Sakuma <koya.sakuma.work@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * Adapted from MolQL project
 */

import * as P from '@molstar/core/util/monadic-parser';
import { Pattern, PatternRefused } from '@molstar/core/util/pattern';
import * as h from '../helper.js';
import { readQueryText, remembered } from '../../language/bounds.js';
import { MolScriptBuilder } from '../../language/builder.js';
const B = MolScriptBuilder;
import type { Expression } from '../../language/expression.js';
import { backwardsRange } from '../../language/residue-range.js';
import { sstrucDict, properties } from './properties.js';
import { operators } from './operators.js';
import { coilExpr, keywords } from './keywords.js';
import { functions } from './functions.js';
import { explain, OwnWords, unknownWord, unsupported, Words } from './explain.js';
import { type WordComparison, addedWord, type LanguageWords, needsComparison } from '../words.js';
import type { PropertyEntry } from '../types.js';
import type { Transpiler } from '../transpiler.js';

// A value is what its property takes (`chain 1` a name, `resid "45"` a number), not what it looks like, so the parts
// below keep a value as it was written until its property is known.

/** A value as written. `"…"` is a pattern (`pattern`), `'…'` plain text. */
interface Written {
  readonly text: string;
  readonly quoted?: boolean;
  readonly pattern?: boolean;
}

/** One side of a comparison: a value, a property, or a number computed from them. */
type Side = { readonly value: Written } | { readonly property: string } | { readonly number: Expression };

const Num = /^[-+]?(\d+(?:\.\d*)?|\.\d+)([eE][-+]?\d+)?$/;
const Letters = 'TEBHGIC';

const read = (name: string): PropertyEntry & { property: Expression } => {
  const ps = properties[name];
  if (ps.isUnsupported) throw unsupported(name);
  return ps as PropertyEntry & { property: Expression };
};

function numberOf(name: string, v: Written): number {
  if (!Num.test(v.text)) throw unknownWord(name, v.text);
  return +v.text;
}

function wrapped(name: string, text: string) {
  return h.wrapValue(read(name).property, text);
}

/** `"…"`: a pattern over the whole value. */
function patternTest(name: string, v: Written): Expression {
  const source = `^(?:${v.text})$`;
  try {
    new Pattern(source);
  } catch (e) {
    if (e instanceof PatternRefused) throw e;
    throw new Error(`'${v.text}' is not a pattern. Text as it is goes in single quotes: ${name} 'CA'`);
  }
  // Mol*'s element symbols are upper case, VMD's `Zn`
  const regex = B.core.type.regex(name === 'element' ? [source, 'i'] : [source]);
  return B.core.str.match([regex, B.core.type.str([read(name).property])]);
}

/** The letters a pattern matches; none where it is not one. */
function lettersOf(text: string): string[] {
  const pattern = new Pattern(`^(?:${text})$`);
  return [...Letters].filter((l) => pattern.test(l));
}

function secondaryStructure(values: readonly Written[]): Expression {
  const letters = new Set<string>();
  for (const v of values) {
    const found = v.pattern
      ? lettersOf(v.text)
      : Letters.includes(v.text.toUpperCase()) && v.text.length === 1
        ? [v.text.toUpperCase()]
        : [];
    if (!found.length) {
      throw new Error(
        `'${v.text}' is not a secondary structure: H (alpha helix), G (3-10), I (pi), E (strand), B (bridge), T (turn) or C (coil)`,
      );
    }
    for (const l of found) letters.add(l);
  }
  const tests = [...letters]
    .filter((l) => l !== 'C')
    .map((l) =>
      B.core.flags.hasAll([B.ammp('secondaryStructureFlags'), B.struct.type.secondaryStructureFlags([sstrucDict[l]])]),
    );
  const groups = tests.length ? B.struct.generator.atomGroups({ 'residue-test': h.orExpr(tests) }) : undefined;
  if (!letters.has('C')) return groups!;
  return groups ? B.struct.combinator.merge([groups, coilExpr()]) : coilExpr();
}

/** `name CA CB`, `resid 5 to 10 12`: the atoms whose property is one of the values. */
function listed(name: string, items: readonly (Written | { range: [Written, Written] })[]): Expression {
  const ps = read(name);
  if (name === 'structure') return secondaryStructure(items.flatMap((i) => ('range' in i ? i.range : [i])));
  const one = (v: Written) => (ps.isNumeric ? numberOf(name, v) : wrapped(name, v.text));
  const tests: Expression[] = [];
  const values: any[] = [];
  for (const i of items) {
    if ('range' in i) {
      const [from, to] = i.range.map(one);
      if (ps.isNumeric ? to < from : i.range[1].text < i.range[0].text) {
        throw backwardsRange(i.range[0].text, i.range[1].text, ' to ');
      }
      tests.push(B.core.rel.inRange([ps.property, from, to]));
    } else if (i.pattern && !ps.isNumeric) tests.push(patternTest(name, i));
    else values.push(one(i));
  }
  if (values.length) tests.push(h.valuesTest(ps.property, values)!);
  return B.struct.generator.atomGroups({ [h.testLevel(ps.property)]: h.orExpr(tests) });
}

/** A side as a number, in arithmetic or against one. */
function numeric(side: Side): Expression | number {
  if ('number' in side) return side.number;
  if ('property' in side) {
    const ps = read(side.property);
    if (!ps.isNumeric) throw new Error(`\`${side.property}\` is not a number`);
    return ps.property;
  }
  const { text } = side.value;
  if (!Num.test(text)) throw unknownWord(text, undefined);
  return +text;
}

const Relations: Record<string, (args: any) => Expression> = {
  '=': B.core.rel.eq,
  '!=': B.core.rel.neq,
  '>': B.core.rel.gr,
  '<': B.core.rel.lt,
  '>=': B.core.rel.gre,
  '<=': B.core.rel.lte,
};
const Mirrored: Record<string, string> = { '>': '<', '<': '>', '>=': '<=', '<=': '>=' };
const Spelled: Record<string, string> = { '==': '=', eq: '=', ne: '!=', lt: '<', le: '<=', gt: '>', ge: '>=' };

function compared(op: string, a: Side, b: Side): Expression {
  // `chain = X`: next to a property that is text, a word in upper case is a value, though `X < 5` reads x
  const text = (s: Side) => 'property' in s && !properties[s.property.toLowerCase()].isNumeric;
  const settle = (s: Side, other: Side): Side => {
    if (!('property' in s)) return s;
    const name = s.property.toLowerCase();
    return name !== s.property && text(other) ? { value: { text: s.property } } : { property: name };
  };
  [a, b] = [settle(a, b), settle(b, a)];
  if (text(b) && !text(a)) return compared(Mirrored[op] ?? op, b, a);

  if ('property' in a && text(a) && 'value' in b) {
    const name = a.property;
    const v = b.value;
    if (name === 'structure') {
      if (op !== '=' && op !== '!=' && op !== '=~') throw new Error(`\`structure\` is one of the letters: structure H`);
      const found = secondaryStructure([op === '=~' ? { ...v, pattern: true } : v]);
      return op === '!=' ? h.invertExpr(found) : found;
    }
    if (op === '=~' || (v.pattern && (op === '=' || op === '!='))) {
      const test = patternTest(name, v);
      return B.struct.generator.atomGroups({ 'atom-test': op === '!=' ? B.core.logic.not([test]) : test });
    }
    return B.struct.generator.atomGroups({ 'atom-test': Relations[op]([read(name).property, wrapped(name, v.text)]) });
  }
  if (op === '=~') throw new Error('`=~` compares text with a pattern: name =~ "C.*"');
  if (text(a) && text(b)) {
    const [x, y] = [a, b].map((s) => read((s as { property: string }).property).property);
    return B.struct.generator.atomGroups({ 'atom-test': Relations[op]([x, y]) });
  }
  // `chain = x`: the word for a name
  if (text(a) && 'property' in a && 'property' in b) throw unknownWord(a.property, b.property);
  // a name in the place of a property: said as that name, before its value is
  for (const [s, other] of [
    [a, b],
    [b, a],
  ]) {
    if ('value' in s && !Num.test(s.value.text)) {
      throw 'property' in other ? unknownWord(other.property, s.value.text) : unknownWord(s.value.text, undefined);
    }
  }
  if ('value' in a && 'value' in b) throw unknownWord(a.value.text, undefined);
  return B.struct.generator.atomGroups({ 'atom-test': Relations[op]([numeric(a), numeric(b)]) });
}

const arithmetic: Record<string, (args: any) => Expression> = {
  '*': B.core.math.mult,
  '/': B.core.math.div,
  '%': B.core.math.mod,
  '^': B.core.math.pow,
  '**': B.core.math.pow,
  '-': B.core.math.sub,
  '+': B.core.math.add,
};
const computed = (op: string, a: Side, b: Side): Side => ({
  number: arithmetic[op]([numeric(settled(a)), numeric(settled(b))]),
});
const settled = (s: Side): Side => ('property' in s ? { property: s.property.toLowerCase() } : s);

/**
 * A bare value of a list. VMD's words are lower case, names of atoms, residues and chains upper: a list ends at a word
 * in lower case (`name CG and …`), and `CG`, `ALL`, `X` are names in it. In upper case it ends at what is read so
 * after a list: AND, OR and NOT, and a word too long to be a name (RESNAME).
 */
function endsList(text: string, first: boolean) {
  if (Words.has(text)) return true;
  if (first || !Words.has(text.toLowerCase())) return false;
  return text.length > 4 || /^(and|or|not)$/i.test(text);
}

const Quoted = [
  P.MonadicParser.regexp(/'((?:[^'\\]|\\.)*)'/, 1).map((x: string) => ({
    text: x.replace(/\\(.)/g, '$1'),
    quoted: true,
  })),
  P.MonadicParser.regexp(/"((?:[^"\\]|\\.)*)"/, 1).map((x: string) => ({ text: x, quoted: true, pattern: true })),
];

function listValue(isNumeric: boolean, first: boolean): P.MonadicParser<Written> {
  const bare = isNumeric
    ? P.MonadicParser.regexp(/[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?(?![\w'.])/)
    : P.MonadicParser.regexp(/[A-Za-z0-9_*][A-Za-z0-9_*']*/);
  const value = bare.chain((text: string) =>
    !isNumeric && endsList(text, first) ? P.MonadicParser.fail('a value') : P.MonadicParser.of({ text }),
  );
  return P.MonadicParser.alt(...Quoted, value) as unknown as P.MonadicParser<Written>;
}

function list(isNumeric: boolean) {
  const item = (first: boolean) =>
    P.MonadicParser.alt(
      P.MonadicParser.seq(
        listValue(isNumeric, first).skip(P.MonadicParser.regexp(isNumeric ? /\s+to\s+/i : /\s+to\s+/)),
        listValue(isNumeric, true),
      ).map((range: any) => ({ range })),
      listValue(isNumeric, first),
    );
  return (
    P.MonadicParser.seqMap(item(true), P.MonadicParser.whitespace.then(item(false)).many(), (first: any, rest: any) => [
      first,
      ...rest,
    ])
      // `x -5 < 3` is a comparison
      .skip(P.MonadicParser.regexp(/(?!\s*(?:[<>=!*/+^%]|-\s))/))
  );
}

const Lists = { number: list(true), text: list(false) };
const PropertyName = P.MonadicParser.regexp(/[A-Za-z]+(?![A-Za-z0-9_'])/).chain((word: string) =>
  Object.hasOwn(properties, word.toLowerCase()) ? P.MonadicParser.of(word) : P.MonadicParser.fail('a property'),
);

const operatorNamed = (name: string) => operators.find((o) => o.name === name)!;
/** `within 5 of`, `exwithin 5 of`, `same residue as`: they take all that follows, `and` and `or` too. */
const wide = operators.filter((o) => o.type === h.prefix && o.name !== 'not');
/** After a word that is a selection by itself (`protein`): another selection, and no word that joins the two. */
const Follows = P.MonadicParser.alt(
  P.MonadicParser.regexp(/\s+(?![\s)]|(?:and|or)(?![A-Za-z0-9_])|$)|(?=\()/i).map(() => true),
  P.MonadicParser.of(false),
);

/** The words added to the call being read: the grammar is made once. */
let current: LanguageWords | undefined;
/** But what VMD has itself. */
const words = () => {
  const added = current;
  return added && { get: (name: string) => (OwnWords.has(name.toLowerCase()) ? undefined : added.get(name)) };
};

const lang = P.MonadicParser.createLanguage({
  Parens: function (r: any) {
    // The operator chain holds a lone group or expression too: one alternative, so an unclosed group is read once per
    // level, not once per alternative (exponential in the depth).
    return r.Operator.wrap(P.MonadicParser.string('('), P.MonadicParser.string(')'));
  },

  Expression: function (r: any) {
    return P.MonadicParser.alt(r.ValueList, r.Comparison, r.Parens, r.Unknown);
  },

  Keywords: () => P.MonadicParser.alt(...h.getKeywordRules(keywords)),

  ValueList: function () {
    return PropertyName.skip(P.MonadicParser.whitespace).chain((word: string) => {
      const name = word.toLowerCase();
      return (properties[name].isNumeric ? Lists.number : Lists.text).map((items: any) => listed(name, items));
    });
  },

  // Which takes what is VMD's (`AtomParser.y`): `not` binds the tightest, then `and`, then `or`; `within … of` and
  // `same … as` take all to their right (`within 5 of protein and name CA` is near those atoms), and so does a word
  // right before a selection (`protein within 5 of …`, `water name O or name H`: both of them are in `water`).
  Unary: function (r: any) {
    const not = operatorNamed('not');
    return P.MonadicParser.alt(
      P.MonadicParser.seqMap(
        addedWord(words, 'of').skip(P.MonadicParser.optWhitespace),
        r.Or,
        ({ word }: any, y: any) => word.of(y) as Expression,
      ),
      r.Added,
      P.MonadicParser.seqMap(not.rule, r.Unary, (x: any, y: any) => not.map(x, y) as Expression),
      ...wide.map((o) => P.MonadicParser.seqMap(o.rule, r.Or, (x: any, y: any) => o.map(x, y) as Expression)),
      r.Word,
      r.Expression,
    );
  },

  /** The values of a word the caller added, compared: `conservation > 0.8`, `site active binding`. */
  Added: function () {
    // a person's name for atoms is a value here: only a word ends the list
    const isWord = (text: string) => {
      const w = words()?.get(text);
      return !!w && !w.isName;
    };
    const value = (first: boolean) =>
      P.MonadicParser.alt(
        ...(Quoted as P.MonadicParser<any>[]),
        P.MonadicParser.regexp(/[-+]?[\w.][\w.*']*/).chain((text: string) =>
          endsList(text, first) || isWord(text) ? P.MonadicParser.fail('a value') : P.MonadicParser.of({ text }),
        ),
      ).map((v: any) => v.text as string);
    const op = P.MonadicParser.alt(
      P.MonadicParser.regexp(/\s*(==|>=|<=|=(?!~)|!=|>|<)\s*/, 1),
      P.MonadicParser.regexp(/\s+(eq|ne|lt|le|gt|ge)\s+/, 1),
    );
    return addedWord(words, 'compare').chain(({ name, word }) =>
      P.MonadicParser.alt(
        P.MonadicParser.seqMap(op, value(true), (o: any, v: any) =>
          word.compare((Spelled[o] ?? o) as WordComparison, [v]),
        ),
        P.MonadicParser.seqMap(
          P.MonadicParser.whitespace.then(value(true)),
          P.MonadicParser.whitespace.then(value(false)).many(),
          (first: any, rest: any) => word.compare('=', [first, ...rest]),
        ),
        // alone: `Word`'s, where it selects
        word.select
          ? P.MonadicParser.fail('a value')
          : P.MonadicParser.of(undefined).map(() => {
              throw needsComparison(name);
            }),
      ),
    );
  },

  Word: function (r: any) {
    const added = addedWord(words, 'select').map(({ word }) => word.select());
    return P.MonadicParser.alt(added as any, r.Keywords).chain((word: any) =>
      Follows.chain((more: boolean) =>
        more
          ? r.Or.map((rest: Expression) => B.struct.modifier.intersectBy({ 0: word, by: rest }))
          : P.MonadicParser.of(word),
      ),
    );
  },

  Or: function (r: any) {
    return remembered(h.combineOperators([operatorNamed('and'), operatorNamed('or')], r.Unary));
  },

  Operator: function (r: any) {
    return r.Or.trim(P.MonadicParser.optWhitespace);
  },

  Query: (r: any) => r.Operator,

  Value: function () {
    return P.MonadicParser.alt(
      ...Quoted,
      P.MonadicParser.regexp(/-?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?(?![\w'.])/).map((text: string) => ({ text })),
      P.MonadicParser.regexp(/[A-Za-z0-9_][A-Za-z0-9_']*/).chain((text: string) =>
        Words.has(text) ? P.MonadicParser.fail('a value') : P.MonadicParser.of({ text }),
      ),
    ).map((value: any): Side => ({ value }));
  },

  ValueParens: function (r: any) {
    // As `Parens`: one alternative a level.
    return r.Sum.wrap(P.MonadicParser.regexp(/\(\s*/), P.MonadicParser.regexp(/\s*\)/));
  },

  ValueFunctions: function (r: any) {
    const argument = r.Sum.map((x: Side) => numeric(settled(x)));
    return P.MonadicParser.alt(...h.getFunctionRules(functions, argument)).map((number: any): Side => ({ number }));
  },

  Sum: function (r: any) {
    const one = P.MonadicParser.alt(
      r.ValueParens,
      r.ValueFunctions,
      PropertyName.map((property: string): Side => ({ property })),
      r.Value,
    );
    // a sign binds tighter than a power, as in VMD: -x^2 is (-x)^2
    const signed: P.MonadicParser<Side> = P.MonadicParser.lazy(() =>
      P.MonadicParser.alt(
        one as P.MonadicParser<any>,
        P.MonadicParser.regexp(/-\s*/)
          .then(signed)
          .map((x: any): Side => ({ number: B.core.math.sub([numeric(settled(x))]) })),
      ),
    );
    const power = h.binaryLeft(P.MonadicParser.regexp(/\s*(\^|\*\*)\s*/, 1), signed, computed);
    const product = h.binaryLeft(P.MonadicParser.regexp(/\s*(\*(?!\*)|[/%])\s*/, 1), power, computed);
    return remembered(h.binaryLeft(P.MonadicParser.regexp(/\s*([-+])\s*/, 1), product, computed));
  },

  Comparison: function (r: any) {
    const op = P.MonadicParser.alt(
      P.MonadicParser.regexp(/\s*(=~|==|>=|<=|=|!=|>|<)\s*/, 1),
      P.MonadicParser.regexp(/\s+(eq|ne|lt|le|gt|ge)\s+/, 1),
    );
    return P.MonadicParser.seq(r.Sum, op, r.Sum).map(([a, o, b]: any) => compared(Spelled[o] ?? o, a, b));
  },

  /** A word that begins no condition: an error that names it. Not where a word of VMD that joins two is due. */
  Unknown: function () {
    return P.MonadicParser.regexp(/[-\w.]+(?:\s+[-\w']+)?/).chain((text: string) => {
      const [word, next] = text.split(/\s+/);
      if (Words.has(word) && !Object.hasOwn(properties, word)) return P.MonadicParser.fail('a condition');
      if (/^(and|or|not)$/i.test(word)) return P.MonadicParser.fail('a condition');
      throw unknownWord(word, next);
    });
  },
});

/** Whether a text is a selection: an error tells to write only what is. */
const reads = (text: string) => {
  try {
    lang.Query.tryParse(text);
    return true;
  } catch {
    return false;
  }
};

export const transpiler: Transpiler = (str, options) => {
  const previous = current;
  current = options?.words;
  try {
    return readQueryText(
      str,
      () => lang.Query.tryParse(str),
      (e) => explain(str, e, reads, options?.words),
    );
  } finally {
    current = previous;
  }
};
