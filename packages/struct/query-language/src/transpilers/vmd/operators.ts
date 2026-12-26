/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Panagiotis Tourlas <panagiot_tourlov@hotmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * Adapted from MolQL project
 */

import * as P from '@molstar/core/util/monadic-parser';
import * as h from '../helper.js';
import { MolScriptBuilder } from '../../language/builder.js';
const B = MolScriptBuilder;
import { properties } from './properties.js';
import type { Expression } from '../../language/expression.js';
import type { OperatorList } from '../types.js';

/** `same … as` an atom's: the atoms of its residue (`residue`), or those with the same value of a property. */
function sameAs(name: string, source: Expression) {
  // the residue itself, of one copy of one chain: its number is `same resid as`
  if (name === 'residue') return B.struct.modifier.wholeResidues({ 0: source });
  const ps = Object.hasOwn(properties, name) ? properties[name] : undefined;
  if (!ps?.property) {
    throw new Error(`\`same ${name} as\` is not read: write same residue, resid, resname, chain, segname or name as`);
  }
  return B.struct.filter.withSameAtomProperties({
    0: B.struct.generator.all(),
    source,
    property: ps.property,
  });
}

export const operators: OperatorList = [
  {
    '@desc': 'Selects atoms that are not included in s1.',
    '@examples': ['not protein'],
    name: 'not',
    type: h.prefix,
    rule: h.prefixOp(/NOT(?![A-Z0-9_])/i),
    map: (op, selection) => h.invertExpr(selection),
  },
  {
    '@desc': 'Selects atoms within a specified distance of a selection',
    '@examples': ['within 5 of name FE'],
    name: 'within',
    type: h.prefix,
    rule: h
      .prefixOp(/WITHIN\s+([-+]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+))\s+OF(?![A-Z0-9_])/i, 1)
      .map((x: any) => parseFloat(x)),
    map: (radius: number, selection: Expression) => {
      return B.struct.modifier.includeSurroundings({ 0: selection, radius });
    },
  },
  {
    '@desc': 'Exclusive within, equivalent to (within 3 of X) and not X',
    '@examples': ['exwithin 10 of resname HEM'],
    name: 'exwithin',
    type: h.prefix,
    rule: h
      .prefixOp(/EXWITHIN\s+([-+]?(?:[0-9]+(?:\.[0-9]+)?|\.[0-9]+))\s+OF(?![A-Z0-9_])/i, 1)
      .map((x: any) => parseFloat(x)),
    map: (radius: number, target: Expression) => {
      return B.struct.modifier.exceptBy({
        '0': B.struct.modifier.includeSurroundings({ 0: target, radius }),
        by: target,
      });
    },
  },
  {
    '@desc': 'Selects atoms which have the same keyword as the atoms in a given selection',
    '@examples': ['same residue as name FE', 'same resid as name FE'],
    name: 'same',
    type: h.prefix,
    rule: h.prefixOp(/SAME\s+([A-Z_]+)\s+AS(?![A-Z0-9_])/i, 1).map((x: string) => x.toLowerCase()),
    map: sameAs,
  },
  {
    '@desc': 'Selects atoms included in both s1 and s2.',
    '@examples': ['backbone and protein'],
    name: 'and',
    type: h.binaryLeft,
    rule: P.MonadicParser.alt(h.infixOp(/AND(?![A-Z0-9_])/i), P.MonadicParser.whitespace),
    map: (op, selection, by) => B.struct.modifier.intersectBy({ 0: selection, by }),
    mapAll: h.everySelection,
  },
  {
    '@desc': 'Selects atoms included in either s1 or s2.',
    '@examples': ['water or protein'],
    name: 'or',
    type: h.binaryLeft,
    rule: h.infixOp(/OR(?![A-Z0-9_])/i),
    map: (op, s1, s2) => B.struct.combinator.merge([s1, s2]),
    mapAll: h.anySelection,
  },
];
