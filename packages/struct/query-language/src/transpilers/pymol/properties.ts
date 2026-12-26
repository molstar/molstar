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

import { MolScriptBuilder } from '../../language/builder.js';
const B = MolScriptBuilder;
import { backwardsRange, residueRangeTest, type ResidueNumber } from '../../language/residue-range.js';
import type { Expression } from '../../language/expression.js';
import { escapeRegExp, orExpr, testExpr } from '../helper.js';
import type { PropertyDict } from '../types.js';

const reFloat = /[-+]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+)/;

/** A value of a list: `+` between them, or a comma with nothing after it (`resn LYS,ARG`), as PyMOL reads both. */
const reList = /[a-zA-Z0-9_'"*+]+(?:,[a-zA-Z0-9_'"*+]+)*/;

/** Quotes around a value, never the prime of an atom's name (`O5'`). */
const unquote = (x: string) => /^(["'])(.*)\1$/.exec(x)?.[2] ?? x;
const listMap = (x: string) => x.split(/[+,]/).map(unquote);
const unique = (xs: string[]) => [...new Set(xs)];

/**
 * A list of names as a test: any case (PyMOL's `ignore_case`; a chain's case counts), `*` for the rest of a name. `*`
 * reads a sugar's old names too (`O5*` is `O5'`).
 */
function namesTest(property: Expression, anyCase: boolean, value: (x: string) => Expression | string = (x) => x) {
  return (x: string) => {
    const names = listMap(x);
    const plain = names.filter((n) => !n.includes('*'));
    const patterns = names.filter((n) => n.includes('*'));
    const values = (anyCase ? unique(plain.flatMap((n) => [n.toUpperCase(), n])) : plain).map(value);
    if (!patterns.length) return values;
    const pattern = patterns.map((n) => n.split('*').map(escapeRegExp).join('.*')).join('|');
    const tests = [
      B.core.str.match([B.core.type.regex([`^(${pattern})$`, anyCase ? 'i' : '']), B.core.type.str([property])]),
    ];
    if (values.length) tests.push(testExpr(property, values));
    return { expr: orExpr(tests) };
  };
}

// a minus may be escaped (`resi \\-55`), as PyMOL writes a negative number
const residueNumber = '\\\\?-?\\d+[A-Za-z]?';
const number = '-?\\d+';
const reNumbers = (n: string) => {
  const range = `${n}(?:[-:]${n})?`;
  return new RegExp(`${range}(?:(?:\\+|,\\s*(?=-?\\d))${range})*`);
};
const reRange = /^(-?\d+)([A-Za-z]?)(?:[-:](-?\d+)([A-Za-z]?))?$/;

/** A list of numbers and ranges (`1+3+10-20`): the single ones as a set, a range as a range, never written out. */
function numbersTest(property: Expression, range: (a: ResidueNumber, b: ResidueNumber) => Expression) {
  return (x: string) => {
    const single: number[] = [];
    const tests: Expression[] = [];
    for (const item of x.replaceAll('\\', '').split(/\+|,\s*/)) {
      const [, from, fromIns, to, toIns] = reRange.exec(item)!;
      if (to === undefined && !fromIns) single.push(+from);
      else {
        const a = { seq: +from, ins: fromIns };
        tests.push(range(a, to === undefined ? a : { seq: +to, ins: toIns }));
      }
    }
    if (single.length) tests.unshift(testExpr(property, single));
    return { expr: orExpr(tests) };
  };
}

const residueNumbers = numbersTest(B.ammp('auth_seq_id'), (a, b) => residueRangeTest(a, b, true));
const atomNumbers = numbersTest(B.ammp('id'), (a, b) => {
  if (b.seq < a.seq) throw backwardsRange(a.seq, b.seq, '-');
  return B.core.rel.inRange([B.ammp('id'), a.seq, b.seq]);
});

/** Elements by their symbols, in any case (`FE`, `Fe`). */
const elementListMap = (x: string) => listMap(x).map(B.es);

/** Has one of these secondary structures. */
const hasSS = (...flags: string[]) =>
  B.core.flags.hasAny([B.ammp('secondaryStructureFlags'), B.struct.type.secondaryStructureFlags(flags)]);

/**
 * `ss H+S`. A loop is a test of its own, a polymer's residue that is neither: a set of no flags asks for any of them in
 * MolQL (`flags.hasAny`), which is the opposite. `''` is what has none, the loops, ligands and water.
 */
function sstrucListMap(x: string) {
  const neither = B.core.logic.not([hasSS('helix', 'beta')]);
  const tests = listMap(x).map((ss) => {
    switch (ss.toUpperCase()) {
      case 'H':
        return hasSS('helix');
      case 'S':
        return hasSS('beta');
      case 'L':
        return B.core.logic.and([neither, B.core.rel.eq([B.ammp('entityType'), 'polymer'])]);
      case '':
        return neither;
      default:
        throw new Error(`ss '${ss}' is not a secondary structure: H (helix), S (sheet) or L (loop)`);
    }
  });
  return { expr: orExpr(tests) };
}

export const properties: PropertyDict = {
  symbol: {
    '@desc': 'chemical-symbol-list: list of 1- or 2-letter chemical symbols from the periodic table',
    '@examples': ['symbol O+N'],
    abbr: ['e.'],
    regex: reList,
    map: elementListMap,
    level: 'atom-test',
    property: B.acp('elementSymbol'),
  },
  name: {
    '@desc': 'atom-name-list: list of up to 4-letter codes for atoms in proteins or nucleic acids',
    '@examples': ['name CA+CB+CG+CD', 'name C*', 'name "CA"'],
    abbr: ['n.'],
    regex: reList,
    map: namesTest(B.ammp('label_atom_id'), true, B.atomName),
    level: 'atom-test',
    property: B.ammp('label_atom_id'),
  },
  resn: {
    '@desc':
      'residue-name-list: list of 3-letter codes for amino acids or list of up to 2-letter codes for nucleic acids',
    '@examples': ['resn ASP+GLU+ASN+GLN', 'resn A+G', 'resn lys', 'resn L*'],
    abbr: ['resname', 'r.'],
    regex: reList,
    map: namesTest(B.ammp('label_comp_id'), true),
    level: 'residue-test',
    property: B.ammp('label_comp_id'),
  },
  resi: {
    '@desc': 'residue-identifier-list list of up to 4-digit residue numbers or residue-identifier-range',
    '@examples': ['resi 1+10+100+1000', 'resi 1-10', 'resi 45A', 'resi -5-10', 'resi 1:10'],
    abbr: ['resident', 'residue', 'resid', 'i.'],
    regex: reNumbers(residueNumber),
    map: residueNumbers,
    level: 'residue-test',
    property: B.ammp('auth_seq_id'),
  },
  alt: {
    '@desc': 'alternate-conformation-identifier-list list of single letters',
    '@examples': ['alt A+B', 'alt ""', 'alt ""+A'],
    abbr: [],
    regex: reList,
    map: listMap,
    level: 'atom-test',
    property: B.ammp('label_alt_id'),
  },
  chain: {
    '@desc': 'chain-identifier-list list of single letters or sometimes numbers',
    '@examples': ['chain A', 'chain A+B'],
    abbr: ['c.'],
    regex: reList,
    map: namesTest(B.ammp('auth_asym_id'), false),
    level: 'chain-test',
    property: B.ammp('auth_asym_id'),
  },
  segi: {
    '@desc': 'segment-identifier-list list of up to 4 letter identifiers',
    '@examples': ['segi lig'],
    abbr: ['segid', 's.'],
    regex: reList,
    map: namesTest(B.ammp('label_asym_id'), false),
    level: 'chain-test',
    property: B.ammp('label_asym_id'),
  },
  flag: {
    '@desc': 'flag-number a single integer from 0 to 31',
    '@examples': ['flag 0'],
    isUnsupported: true,
    abbr: ['f.'],
    regex: /[0-9]+/,
    map: (x) => parseInt(x),
    level: 'atom-test',
  },
  numeric_type: {
    '@desc': 'type-number a single integer',
    '@examples': ['nt. 5'],
    isUnsupported: true,
    abbr: ['nt.'],
    regex: /[0-9]+/,
    map: (x) => parseInt(x),
    level: 'atom-test',
  },
  text_type: {
    '@desc': 'type-string a list of up to 4 letter codes',
    '@examples': ['text_type HA+HC'],
    isUnsupported: true,
    abbr: ['tt.'],
    regex: reList,
    map: listMap,
    level: 'atom-test',
  },
  id: {
    '@desc': 'external-index-number a single integer',
    '@examples': ['id 23'],
    regex: reNumbers(number),
    map: atomNumbers,
    level: 'atom-test',
    property: B.ammp('id'),
  },
  index: {
    '@desc': 'internal-index-number a single integer',
    '@examples': ['index 11', 'index 1-10'],
    regex: reNumbers(number),
    map: atomNumbers,
    level: 'atom-test',
    property: B.ammp('id'),
  },
  ss: {
    '@desc':
      'secondary-structure-type list of single letters. Helical regions should be assigned H and sheet regions S. Loop regions can either be assigned L or be blank.',
    '@examples': ['ss H+S+L', 'ss S+""'],
    abbr: [],
    regex: reList,
    map: sstrucListMap,
    level: 'residue-test',
    property: B.ammp('secondaryStructureFlags'),
  },

  b: {
    '@desc': 'comparison-operator b-factor-value a real number',
    '@examples': ['b > 10'],
    isNumeric: true,
    abbr: [],
    regex: reFloat,
    map: (x) => parseFloat(x),
    level: 'atom-test',
    property: B.ammp('B_iso_or_equiv'),
  },
  q: {
    '@desc': 'comparison-operator occupancy-value a real number',
    '@examples': ['q <0.50'],
    isNumeric: true,
    abbr: [],
    regex: reFloat,
    map: (x) => parseFloat(x),
    level: 'atom-test',
    property: B.ammp('occupancy'),
  },
  formal_charge: {
    '@desc': 'comparison-operator formal charge-value an integer',
    '@examples': ['fc. = -1'],
    isNumeric: true,
    abbr: ['fc.'],
    regex: reFloat,
    map: (x) => parseFloat(x),
    level: 'atom-test',
    property: B.ammp('pdbx_formal_charge'),
  },
  partial_charge: {
    '@desc': 'comparison-operator partial charge-value a real number',
    '@examples': ['pc. > 1'],
    isUnsupported: true,
    isNumeric: true,
    abbr: ['pc.'],
    regex: reFloat,
    map: (x) => parseFloat(x),
    level: 'atom-test',
  },
  elem: {
    '@desc': 'chemical-symbol-list: list of 1- or 2-letter chemical symbols from the periodic table',
    '@examples': ['elem N', 'elem C+N', 'elem Fe'],
    regex: reList,
    map: elementListMap,
    level: 'atom-test',
    property: B.acp('elementSymbol'),
  },
};
