/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Panagiotis Tourlas <panagiot_tourlov@hotmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * Adapted from MolQL project
 */

// https://pymol.org/dokuwiki/doku.php?id=selection:alpha
// https://pymolwiki.org/index.php/Selection_Algebra
// https://github.com/evonove/pymol/blob/master/pymol/layer3/Selector.cpp

import * as P from '@molstar/core/util/monadic-parser';
import * as h from '../helper.js';
import { readQueryText } from '../../language/bounds.js';
import { MolScriptBuilder } from '../../language/builder.js';
const B = MolScriptBuilder;
import { properties } from './properties.js';
import { operators } from './operators.js';
import { keywords } from './keywords.js';
import { explain, OwnWords, Reserved } from './explain.js';
import { type LanguageWord, addedWord, needsComparison, UnknownWordError } from '../words.js';
import type { AtomGroupArgs } from '../types.js';
import type { TranspileOptions, Transpiler } from '../transpiler.js';
import type { Expression } from '../../language/expression.js';

const propertiesDict = h.getPropertyRules(properties);

const slash = P.MonadicParser.string('/');

/** The options of the call being parsed: the grammar is made once, so a call's names are read from here. */
let current: TranspileOptions | undefined;

/** An object or a named selection, through the caller's `resolveName`. */
function resolveName(name: string): Expression {
  const resolve = current?.resolveName;
  if (!resolve) throw new Error(`property 'object' not supported, value '${name}'`);
  const e = resolve(name);
  if (!e) throw new UnknownWordError(`no object or selection named '${name}'`, name, false);
  return e;
}

/** A field of a macro, any of its values where it is empty or `*`. */
function macroField(rule: P.MonadicParser<any>): P.MonadicParser<any> {
  return P.MonadicParser.alt(
    P.MonadicParser.regexp(/\*(?=\/|`|\s|\)|$)/).map(() => null),
    rule,
    P.MonadicParser.of(null),
  );
}

const field = (name: string) => macroField(propertiesDict[name]).map((x: any) => ({ [name]: x }));
/** Two properties of one field: `LYS`10`, `CA`A`. */
const fieldPair = (a: string, b: string) =>
  P.MonadicParser.seqMap(field(a), P.MonadicParser.string('`').then(field(b)), (x: any, y: any) => ({ ...x, ...y }));

/** A macro's fields in PyMOL's order (Selector.cpp): a residue is a number, or a name where no digit begins it. */
const MacroFields: readonly P.MonadicParser<any>[] = [
  macroField(P.MonadicParser.regexp(/[\w.-]+/)).map((object: any) => ({ object })),
  field('segi'),
  field('chain'),
  P.MonadicParser.alt(
    fieldPair('resn', 'resi'),
    propertiesDict.resi.map((resi: any) => ({ resi })),
    P.MonadicParser.regexp(/(?!\d)/).then(field('resn')),
    P.MonadicParser.of({}),
  ),
  P.MonadicParser.alt(fieldPair('name', 'alt'), field('name')),
];

/** The fields with a slash between each. */
function macro(fields: readonly P.MonadicParser<any>[]): P.MonadicParser<any> {
  const [first, ...rest] = fields;
  return P.MonadicParser.seq(first, ...rest.map((f) => slash.then(f))).map((xs: any) => Object.assign({}, ...xs));
}

function atomSelectionQuery(x: any) {
  const tests: AtomGroupArgs = {};
  const props: { [k: string]: any[] } = {};

  // The macro's object field (`/1abc//A`) names an object: its atoms, intersected with the rest of the macro.
  const object = x.object ? resolveName(x.object) : undefined;
  let rest = false;
  for (const k in x) {
    if (k === 'object') continue;
    const ps = properties[k];
    if (!ps) {
      throw new Error(`property '${k}' not supported, value '${x[k]}'`);
    }
    if (x[k] === null) continue;
    rest = true;
    if (!props[ps.level]) props[ps.level] = [];
    props[ps.level].push(x[k]);
  }

  for (const p in props) {
    tests[p] = h.andExpr(props[p]);
  }

  const groups = B.struct.generator.atomGroups(tests);
  if (!object) return groups;
  return rest ? B.struct.modifier.intersectBy({ 0: groups, by: object }) : object;
}

/** A piece of a selection as written: a selection, or an operator with its argument (a distance) read. */
type Piece =
  | { readonly atoms: Expression }
  | {
      readonly kind: 'prefix' | 'infix' | 'postfix';
      readonly binding: number;
      readonly map: (...args: any[]) => any;
      readonly mapAll?: (selections: Expression[]) => Expression;
    }
  /** A chain of one operator, made once its end is known. */
  | { readonly chain: Expression[]; readonly mapAll: (selections: Expression[]) => Expression };

function operatorRule(kind: 'prefix' | 'infix' | 'postfix', type: unknown): P.MonadicParser<Piece> {
  return P.MonadicParser.alt(
    ...operators
      .filter((o) => o.type === type)
      .map((o) => {
        const map: any = o.isUnsupported ? h.makeError(`operator '${o.name}' not supported`) : o.map;
        return o.rule.map(
          (x: any): Piece => ({
            kind,
            binding: o.binding!,
            map: (...args: Expression[]) => map(x, ...args),
            mapAll: o.mapAll,
          }),
        );
      }),
  ) as P.MonadicParser<any>;
}

/** The words the caller added, but what PyMOL has itself. */
const words = () => {
  const added = current?.words;
  return added && { get: (name: string) => (OwnWords.has(name.toLowerCase()) ? undefined : added.get(name)) };
};
/** An added word that takes the selection after it: as `byres` does. */
const AddedOperator = addedWord(words, 'of')
  .skip(P.MonadicParser.optWhitespace)
  .map(
    ({ word }): Piece => ({
      kind: 'prefix',
      binding: operators.find((o) => o.name === 'byresidue')!.binding!,
      map: (atoms: Expression) => word.of(atoms),
    }),
  );

const PrefixOperator = P.MonadicParser.alt(AddedOperator, operatorRule('prefix', h.prefix)) as P.MonadicParser<Piece>;
const InfixOperator = operatorRule('infix', h.binaryLeft);
const PostfixOperator = operatorRule('postfix', h.postfix);
const Bindings = [...new Set(operators.map((o) => o.binding!))].sort((a, b) => b - a);

/**
 * The pieces as one selection, in PyMOL's order: the operators that bind the tightest first, from the left; one whose
 * neighbour is not a selection yet waits for it. So `organic around 5 and polymer` is the polymer near the ligand, and
 * `chain A and organic around 5` what is near both.
 */
function reduce(pieces: Piece[]): Expression {
  let left = pieces;
  for (const least of Bindings) left = reduceFrom(left, least);
  return atomsOf(left[0])!;
}

const atomsOf = (p: Piece | undefined): Expression | undefined => {
  if (!p) return undefined;
  if ('atoms' in p) return p.atoms;
  if (!('chain' in p)) return undefined;
  return p.chain.length > 1 ? p.mapAll(p.chain) : p.chain[0];
};

/** `pieces` with the operators that bind at least so tight done. */
function reduceFrom(pieces: readonly Piece[], least: number): Piece[] {
  const out: Piece[] = [];
  const operator = (p: Piece | undefined, kind: string) =>
    p && 'kind' in p && p.kind === kind && p.binding >= least ? p : undefined;
  const isAtoms = (p: Piece | undefined): p is Piece => !!p && !('kind' in p);
  for (const piece of pieces) {
    out.push(piece);
    for (;;) {
      const here = out[out.length - 1];
      if (isAtoms(here)) {
        const before = out[out.length - 2];
        const prefix = operator(before, 'prefix');
        const infix = operator(before, 'infix');
        const of = out[out.length - 3];
        if (prefix) out.splice(-2, 2, { atoms: prefix.map(atomsOf(here)) });
        else if (infix && isAtoms(of)) {
          const { mapAll } = infix;
          if (mapAll && 'chain' in of && of.mapAll === mapAll) {
            of.chain.push(atomsOf(here)!);
            out.length -= 2;
          } else if (mapAll) out.splice(-3, 3, { chain: [atomsOf(of)!, atomsOf(here)!], mapAll });
          else out.splice(-3, 3, { atoms: infix.map(atomsOf(of), atomsOf(here)) });
        } else break;
      } else {
        const postfix = operator(here, 'postfix');
        const of = out[out.length - 2];
        if (!postfix || !isAtoms(of)) break;
        out.splice(-2, 2, { atoms: postfix.map(atomsOf(of)) });
      }
    }
  }
  return out;
}

const lang = P.MonadicParser.createLanguage({
  Parens: function (r: any) {
    // An operator chain holds a lone group or expression too (`((a) within 5 of b)`, `(chain A)`): one alternative, so
    // an unclosed group is read once per level, not once per alternative (three a level was exponential in the depth).
    return r.Operator.wrap(P.MonadicParser.regexp(/\(\s*/), P.MonadicParser.regexp(/\s*\)/));
  },

  Expression: function (r: any) {
    return P.MonadicParser.alt(
      r.Added,
      r.Keywords,
      r.AtomSelectionMacro.map(atomSelectionQuery),
      r.NamedAtomProperties,
      r.Pepseq,
      r.Rep,
      r.Object,
    );
  },

  // A word the caller added: alone (`pocket`), or its values compared (`conservation > 0.8`, `site active+binding`).
  Added: function () {
    const value = P.MonadicParser.alt(
      P.MonadicParser.regexp(/"([^"]*)"|'([^']*)'/).map((x: string) => x.slice(1, -1)),
      P.MonadicParser.regexp(/[-+]?[\w.][\w.*']*/),
    );
    const list = value.sepBy1(P.MonadicParser.regexp(/\+|,(?=\S)/));
    const compared = (word: LanguageWord) =>
      P.MonadicParser.alt(
        P.MonadicParser.seqMap(P.MonadicParser.regexp(/\s*(>=|<=|==|!=|=|>|<)\s*/, 1), list, (op: any, values: any) =>
          word.compare!(op === '==' ? '=' : op, values),
        ),
        P.MonadicParser.regexp(/\s+/).then(
          list.chain((values: string[]) =>
            values.length === 1 && (Reserved.has(values[0].toLowerCase()) || words()?.get(values[0]))
              ? P.MonadicParser.fail('a value')
              : P.MonadicParser.of(word.compare!('=', values)),
          ),
        ),
      );
    const word = P.MonadicParser.alt(
      addedWord(words, 'compare').chain(({ name, word }) => {
        const alone = P.MonadicParser.of(undefined).map(() => {
          if (!word.select) throw needsComparison(name);
          return word.select();
        });
        return P.MonadicParser.alt(compared(word) as any, alone as any);
      }),
      addedWord(words, 'select').map(({ word }) => word.select()),
    );
    return word;
  },

  // After a slash the fields are read from the object on, any of the last left out; without one from the name back
  // (`1crn//A` is the atoms named A of a chain 1crn).
  AtomSelectionMacro: function () {
    const fromObject = MacroFields.map((_, i) => macro(MacroFields.slice(0, i + 1))).reverse();
    const toName = MacroFields.slice(0, -1).map((_, i) => macro(MacroFields.slice(i)));
    return P.MonadicParser.alt(slash.then(P.MonadicParser.alt(...fromObject)), ...toName);
  },

  NamedAtomProperties: function () {
    return P.MonadicParser.alt(...h.getNamedPropertyRules(properties));
  },

  Keywords: () => P.MonadicParser.alt(...h.getKeywordRules(keywords)),

  ObjectProperty: () => {
    const w = h.getReservedWords(properties, keywords, operators).sort(h.strLenSortFn).map(h.escapeRegExp).join('|');
    // Not a reserved word (a keyword, property or operator) as a whole word: a name may start with one (`b2`, `both`).
    return P.MonadicParser.regexp(new RegExp(`(?!(${w})(?![A-Z0-9_]))[A-Z0-9_]+`, 'i'));
  },
  Object: (r: any) => {
    return P.MonadicParser.alt(
      // `model 1cbs` (`m.`, `object`): the name of an entry as it is written, dots and dashes too
      P.MonadicParser.regexp(/(?:MODEL|OBJECT|m\.|o\.)\s+([\w.-]+)/i, 1).map((x: string) => resolveName(x)),
      // `%name`: a name that is also a word of the language
      P.MonadicParser.regexp(/%([\w.-]+)/, 1).map((x: string) => resolveName(x)),
      r.ObjectProperty.notFollowedBy(slash).map((x: string) => resolveName(x)),
    );
  },

  // Selects peptide sequence matching upper-case one-letter
  // sequence SEQ (see also FindSeq).
  // PEPSEQ seq
  Pepseq: () => {
    return P.MonadicParser.regexp(/(PEPSEQ|ps\.)\s+([a-z]+)/i, 2).map(h.makeError(`operator 'pepseq' not supported`));
  },

  // Selects atoms which show representation rep.
  // REP rep
  Rep: () => {
    return P.MonadicParser.regexp(
      /REP\s+(lines|spheres|mesh|ribbon|cartoon|sticks|dots|surface|labels|extent|nonbonded|nb_spheres|slice|extent|slice|dashes|angles|dihedrals|cgo|cell|callback|everything)/i,
      1,
    ).map(h.makeError(`operator 'rep' not supported`));
  },

  // The pieces in a row, each read once; which operator takes what is `reduce`'s.
  Operator: function (r: any) {
    const operand = P.MonadicParser.seq(
      PrefixOperator.many(),
      P.MonadicParser.alt(r.Parens, r.Expression),
      PostfixOperator.many(),
    ).map(([before, atoms, after]: any) => [...before, { atoms }, ...after]);
    return P.MonadicParser.seqMap(
      operand,
      P.MonadicParser.seq(InfixOperator, operand).many(),
      (first: any, rest: any) => reduce([...first, ...rest.flatMap(([op, pieces]: any) => [op, ...pieces])]),
    );
  },

  Query: function (r: any) {
    return r.Operator.trim(P.MonadicParser.optWhitespace);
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
  current = options;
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
