/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Panagiotis Tourlas <panagiot_tourlov@hotmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 *
 * Adapted from MolQL project
 */

import type * as P from '@molstar/core/util/monadic-parser';
import type { Expression } from '../language/expression.js';

export interface AtomGroupArgs {
  [index: string]: any;
  'entity-test'?: Expression;
  'chain-test'?: Expression;
  'residue-test'?: Expression;
  'atom-test'?: Expression;
  groupBy?: Expression;
}

export interface Keyword {
  '@desc': string;
  abbr?: string[];
  map?: () => Expression /* not given means the keyword is unsupported */;
}

export type KeywordDict = { [name: string]: Keyword };

/** A property as a grammar that reads values itself needs it (VMD's). */
export interface PropertyEntry {
  '@desc': string;
  '@examples': string[];
  isUnsupported?: boolean;
  isNumeric?: boolean;
  abbr?: string[];
  level: 'atom-test' | 'residue-test' | 'chain-test' | 'entity-test';
  property?: Expression;
}

export type PropertyEntries = { [name: string]: PropertyEntry };

export interface Property extends PropertyEntry {
  regex: RegExp;
  map: (s: string) => any;
}

export type PropertyDict = { [name: string]: Property };

export interface Operator {
  '@desc': string;
  '@examples': string[];
  name: string;
  abbr?: string[];
  isUnsupported?: boolean;
  /** How tight it binds, the higher the tighter, in a language whose grammar orders its operators by a number. */
  binding?: number;
  type: (p1: P.MonadicParser<any>, p2: P.MonadicParser<any>, fn: any, all?: any) => P.MonadicParser<any>;
  rule: P.MonadicParser<any>;
  map: (x: any, y: any, z?: any) => Expression | Expression[];
  /** A chain of it, in one call. */
  mapAll?: (selections: Expression[]) => Expression;
}

export type OperatorList = Operator[];

export interface Function {
  '@desc': string;
  '@examples': string[];
  map?: (x: any) => Expression /* not given means the keyword is unsupported */;
}

export type FunctionDict = { [name: string]: Function };
