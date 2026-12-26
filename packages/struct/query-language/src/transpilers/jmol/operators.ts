/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Koya Sakuma <koya.sakuma.work@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * Adapted from MolQL project
 */

import * as P from '@molstar/core/util/monadic-parser';
import * as h from '../helper.js';
import { MolScriptBuilder } from '../../language/builder.js';
const B = MolScriptBuilder;
import type { OperatorList } from '../types.js';

export const operators: OperatorList = [
  {
    '@desc': 'Selects atoms that are not included in s1.',
    '@examples': ['not ARG'],
    name: 'not',
    type: h.prefix,
    rule: P.MonadicParser.alt(
      h.prefixOp(/NOT(?![A-Z0-9_])/i),
      P.MonadicParser.string('!').skip(P.MonadicParser.optWhitespace),
    ),
    map: (op, selection) => h.invertExpr(selection),
  },
  {
    '@desc': 'Selects atoms included in both s1 and s2.',
    '@examples': ['ASP and .CA'],
    name: 'and',
    type: h.binaryLeft,
    rule: h.infixOp(/AND(?![A-Z0-9_])|&/i),
    map: (op, selection, by) => B.struct.modifier.intersectBy({ 0: selection, by }),
    mapAll: h.everySelection,
  },
  {
    '@desc': 'Selects atoms included in either s1 or s2.',
    '@examples': ['ASP or GLU'],
    name: 'or',
    type: h.binaryLeft,
    rule: h.infixOp(/OR(?![A-Z0-9_])|\||,/i),
    map: (op, s1, s2) => B.struct.combinator.merge([s1, s2]),
    mapAll: h.anySelection,
  },
];
