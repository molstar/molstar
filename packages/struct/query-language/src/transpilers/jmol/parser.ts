/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Koya Sakuma < koya.sakuma.work@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * Adapted from MolQL project
 */

import * as P from '@molstar/core/util/monadic-parser';
import * as h from '../helper.js';
import { readQueryText, remembered } from '../../language/bounds.js';
import { MolScriptBuilder } from '../../language/builder.js';
const B = MolScriptBuilder;
import { properties, structureTest } from './properties.js';
import { operators } from './operators.js';
import { keywords } from './keywords.js';
import { explain, NotCompared, OwnWords } from './explain.js';
import { addedWord, type LanguageWords } from '../words.js';
import { backwardsRange } from '../../language/residue-range.js';
import type { AtomGroupArgs } from '../types.js';
import type { Transpiler } from '../transpiler.js';
import type { OperatorList } from '../types.js';
import type { Expression } from '../../language/expression.js';

/** A value in quotes: text, with `*` and `?` for letters left open. */
interface Quoted {
  readonly quoted: string;
}
const isQuoted = (x: any): x is Quoted => typeof x?.quoted === 'string';

/** The properties whose values are numbers: `resno = "5"` is `resno = 5`. */
const Numeric: ReadonlySet<unknown> = new Set(
  Object.values(properties)
    .filter((p) => p.property && typeof p.map('1') === 'number')
    .map((p) => p.property),
);

/**
 * Text against a value in quotes, as Jmol's `=` (`javajs/util/PT.java`, `isMatch`): in any case; `*` at an end is the
 * rest of it, `?` one letter, at an end one at most.
 */
function matches(property: Expression, value: string): Expression {
  const body = /^(\*?)(\?*)(.*?)(\?*)(\*?)$/s.exec(value === '*' ? '**' : value)!;
  const [, start, first, middle, last, end] = body;
  const inner = [...middle].map((c) => (c === '?' ? '.' : h.escapeRegExp(c))).join('');
  const some = (marks: string) => (marks ? `.{0,${marks.length}}` : '');
  const pattern = `^${start ? '.*' : some(first)}${inner}${end ? '.*' : some(last)}$`;
  return B.core.str.match([B.core.type.regex([pattern, 'i']), B.core.type.str([property])]);
}

/** Text against `LIKE`'s value (`isLike`): case counts, `*` at an end is the rest of it. */
function isLike(property: Expression, value: string): Expression {
  const [, start, middle, end] = /^(\*?)(.*?)(\*?)$/s.exec(value)!;
  const pattern = `^${start ? '.*' : ''}${h.escapeRegExp(middle)}${end ? '.*' : ''}$`;
  return B.core.str.match([B.core.type.regex([pattern]), B.core.type.str([property])]);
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

/** `a op b`: each a property (an expression, or `'structure'`) or a value. */
function compared(op: string, a: any, b: any): Expression {
  const isProperty = (x: any) => x?.head !== undefined || x === 'structure';
  if (!isProperty(a) && isProperty(b)) return compared(Mirrored[op] ?? op, b, a);
  if (a === 'structure') {
    if (op !== '=' && op !== '!=') throw new Error(`'structure' is compared with = or !=, not '${op}'`);
    const test = structureTest(isQuoted(b) ? b.quoted : b);
    return op === '!=' ? B.core.logic.not([test]) : test;
  }
  if (op === 'LIKE') return isLike(a, isQuoted(b) ? b.quoted : String(b));
  if (isQuoted(b)) {
    if (Numeric.has(a)) {
      const n = Number(b.quoted);
      if (!b.quoted.trim() || Number.isNaN(n)) throw new Error(`"${b.quoted}" is not a number`);
      return Relations[op]([a, n]);
    }
    if (op !== '=' && op !== '!=') throw new Error(`text is compared with =, != or LIKE, not '${op}'`);
    const test = matches(a, b.quoted);
    return op === '!=' ? B.core.logic.not([test]) : test;
  }
  return Relations[op]([a, isProperty(a) && !isProperty(b) ? h.wrapValue(a, b) : b]);
}

// <, <=, =, >=, >, !=, and LIKE
const valueOperators: OperatorList = [
  {
    '@desc': 'value comparisons',
    '@examples': [],
    name: '=',
    abbr: ['=='],
    type: h.binaryLeft,
    rule: P.MonadicParser.regexp(/\s*(LIKE(?![A-Z0-9_])|>=|<=|==|=|!=|>|<)\s*/i, 1).map((op: string) =>
      op === '==' ? '=' : op.toUpperCase(),
    ),
    map: (op, e1, e2) => B.struct.generator.atomGroups({ 'atom-test': compared(op, e1, e2) }),
  },
];

function atomExpressionQuery(x: any[]) {
  const [resname, resnoRange, resno, inscode, chainname, atomname, altloc] = x[1];
  const tests: AtomGroupArgs = {};

  if (chainname) {
    // TODO: should be configurable, there is an option in Jmol to use auth or label
    tests['chain-test'] = B.core.rel.eq([B.ammp('auth_asym_id'), chainname]);
  }

  const resProps = [];
  if (resname) resProps.push(B.core.rel.eq([B.ammp('label_comp_id'), resname]));
  if (resnoRange) {
    if (resnoRange[1] < resnoRange[0]) throw backwardsRange(resnoRange[0], resnoRange[1], '-');
    resProps.push(
      B.core.logic.and([
        B.core.rel.gre([B.ammp('auth_seq_id'), resnoRange[0]]),
        B.core.rel.lte([B.ammp('auth_seq_id'), resnoRange[1]]),
      ]),
    );
  }
  // 0 is a number of a residue
  if (resno !== null) resProps.push(B.core.rel.eq([B.ammp('auth_seq_id'), resno]));
  if (inscode) resProps.push(B.core.rel.eq([B.ammp('pdbx_PDB_ins_code'), inscode]));
  if (resProps.length) tests['residue-test'] = h.andExpr(resProps);

  const atomProps = [];
  if (atomname) atomProps.push(B.core.rel.eq([B.ammp('auth_atom_id'), atomname]));
  if (altloc) atomProps.push(B.core.rel.eq([B.ammp('label_alt_id'), altloc]));
  if (atomProps.length) tests['atom-test'] = h.andExpr(atomProps);

  return B.struct.generator.atomGroups(tests);
}

/** The words added to the call being read: the grammar is made once. */
let current: LanguageWords | undefined;
/** But what Jmol has itself. */
const words = () => {
  const added = current;
  return added && { get: (name: string) => (OwnWords.has(name.toLowerCase()) ? undefined : added.get(name)) };
};

const lang = P.MonadicParser.createLanguage({
  Integer: () =>
    P.MonadicParser.regexp(/-?[0-9]+/)
      .map(Number)
      .desc('integer'),

  Parens: function (r: any) {
    // The operator chain holds a lone group or expression too: one alternative, so an unclosed group is read once per
    // level, not once per alternative (exponential in the depth).
    return r.Operator.wrap(P.MonadicParser.regexp(/\(\s*/), P.MonadicParser.regexp(/\s*\)/));
  },

  Expression: function (r: any) {
    return P.MonadicParser.alt(
      // what the caller added selects by itself; its values are compared in PyMOL's and VMD's text
      addedWord(words, 'select').map(({ word }) => word.select()),
      P.MonadicParser.alt(addedWord(words, 'compare') as any, addedWord(words, 'of') as any).map(({ name }: any) => {
        throw new Error(`'${name}' is read alone in Jmol's text: write it in PyMOL's (pymol: ${name} …)`);
      }),

      r.Keywords,

      r.AtomExpression.map(atomExpressionQuery),

      r.Within.map((x: [number, Expression]) => B.struct.modifier.includeSurroundings({ 0: x[1], radius: x[0] })),
      r.ValueQuery,

      r.Element.map((x: string) =>
        B.struct.generator.atomGroups({
          'atom-test': B.core.rel.eq([B.acp('elementSymbol'), B.struct.type.elementSymbol(x)]),
        }),
      ),
      r.Resname.map((x: string) =>
        B.struct.generator.atomGroups({
          'residue-test': B.core.rel.eq([B.ammp('label_comp_id'), x]),
        }),
      ),
    );
  },

  Operator: function (r: any) {
    return remembered(h.combineOperators(operators, P.MonadicParser.alt(r.Parens, r.Expression)));
  },

  AtomExpression: function (r: any) {
    return P.MonadicParser.seq(
      P.MonadicParser.lookahead(r.AtomPrefix),
      P.MonadicParser.seq(
        r.BracketedResname.or(P.MonadicParser.of(null)),
        r.ResnoRange.or(P.MonadicParser.of(null)),
        r.Resno.or(P.MonadicParser.of(null)),
        r.Inscode.or(P.MonadicParser.of(null)),
        r.Chainname.or(P.MonadicParser.of(null)),
        r.Atomname.or(P.MonadicParser.of(null)),
        r.Altloc.or(P.MonadicParser.of(null)),
        r.Model.or(P.MonadicParser.of(null)),
      ),
    ).desc('expression');
  },

  AtomPrefix: () => P.MonadicParser.regexp(/[\[0-9:^%/.-]/).desc('atom-prefix'),

  Chainname: () => P.MonadicParser.regexp(/:([A-Za-z]{1,3})/, 1).desc('chainname'),
  Model: () =>
    P.MonadicParser.regexp(/\/([0-9]+)/, 1)
      .map(Number)
      .desc('model'),
  Element: () => P.MonadicParser.regexp(/_([A-Za-z]{1,3})/, 1).desc('element'),
  Atomname: () =>
    P.MonadicParser.regexp(/\.([a-zA-Z0-9]{1,4})/, 1)
      .map(B.atomName)
      .desc('atomname'),
  // a residue named as a word that joins or negates goes in brackets: [AND]
  Resname: () => P.MonadicParser.regexp(/(?!(?:not|and|or)(?![A-Za-z0-9_]))[a-zA-Z0-9]{1,4}/i).desc('resname'),
  Resno: (r: any) => r.Integer.desc('resno'),
  Altloc: () => P.MonadicParser.regexp(/%([a-zA-Z0-9])/, 1).desc('altloc'),
  Inscode: () => P.MonadicParser.regexp(/\^([a-zA-Z0-9])/, 1).desc('inscode'),

  BracketedResname: () => P.MonadicParser.regexp(/\[([a-zA-Z0-9]{1,4})\]/, 1).desc('bracketed-resname'),
  ResnoRange: (r: any) => {
    return P.MonadicParser.seq(
      r.Integer.skip(
        P.MonadicParser.seq(P.MonadicParser.optWhitespace, P.MonadicParser.string('-'), P.MonadicParser.optWhitespace),
      ),
      r.Integer,
    ).desc('resno-range');
  },
  Within: (r: any) => {
    return P.MonadicParser.regexp(/within/i)
      .skip(P.MonadicParser.regexp(/\s*\(\s*/))
      .then(
        P.MonadicParser.seq(
          P.MonadicParser.regexp(/\d+(?:\.\d*)?|\.\d+/)
            .map(Number)
            .skip(P.MonadicParser.regexp(/\s*,\s*/)),
          r.Query,
        ),
      )
      .skip(P.MonadicParser.regexp(/\)/));
  },

  Keywords: () => P.MonadicParser.alt(...h.getKeywordRules(keywords)).desc('keyword'),

  Query: function (r: any) {
    return r.Operator.trim(P.MonadicParser.optWhitespace);
  },

  Number: function () {
    return P.MonadicParser.regexp(/-?(0|[1-9][0-9]*)([.][0-9]+)?([eE][+-]?[0-9]+)?/)
      .map(Number)
      .desc('number');
  },

  String: function () {
    const w = h.getReservedWords(properties, keywords, operators).sort(h.strLenSortFn).map(h.escapeRegExp).join('|');
    return P.MonadicParser.alt(
      P.MonadicParser.regexp(new RegExp(`(?!(${w}))[A-Z0-9_]+`, 'i')),
      P.MonadicParser.regexp(/'((?:[^'\\]|\\.)*)'/, 1).map((x: string) => ({ quoted: x.replace(/\\(.)/g, '$1') })),
      P.MonadicParser.regexp(/"((?:[^"\\]|\\.)*)"/, 1).map((x: string) => ({ quoted: x.replace(/\\(.)/g, '$1') })),
    ).desc('string');
  },

  Value: function (r: any) {
    return P.MonadicParser.alt(r.Number, r.String);
  },

  ValueParens: function (r: any) {
    // As `Parens`: one alternative a level.
    return r.ValueOperator.wrap(P.MonadicParser.string('('), P.MonadicParser.string(')'));
  },

  ValuePropertyNames: function () {
    return P.MonadicParser.alt(...h.getPropertyNameRules(properties, /LIKE|>=|<=|=|!=|>|<|\)|\s/i));
  },

  ValueOperator: function (r: any) {
    return remembered(h.combineOperators(valueOperators, P.MonadicParser.alt(r.ValueParens, r.ValueExpressions)));
  },

  ValueExpressions: function (r: any) {
    return P.MonadicParser.alt(r.Value, r.ValuePropertyNames);
  },

  ValueQuery: function (r: any) {
    return P.MonadicParser.alt(
      r.ValueOperator.map((x: any) => {
        if (x.head) {
          if (x.head.name.startsWith('structure-query.generator')) return x;
        } else {
          if (typeof x === 'string' && x.length <= 4) {
            return B.struct.generator.atomGroups({
              'residue-test': B.core.rel.eq([B.ammp('label_comp_id'), x]),
            });
          }
        }
        throw new Error(NotCompared);
      }),
    );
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
