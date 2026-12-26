/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Panagiotis Tourlas <panagiot_tourlov@hotmail.com>
 *
 * Adapted from MolQL project
 */

import { Expression } from '../language/expression.js';
import type { MSymbol } from '../language/symbol.js';
import type { LanguageWords } from './words.js';

/** What a transpiler is told about the names its text may use besides the language's own words. */
export interface TranspileOptions {
  /**
   * A name that is not a keyword, property or operator (PyMOL: an object or a named selection, `lig`, `/1abc//A`) as
   * MolQL; undefined when there is no such name. Without it, such names fail as before.
   */
  resolveName?(name: string): Expression | undefined;
  /**
   * Words added to the language. A word of the language's own is read as its own, unless it is one this transpiler does
   * not support; a word added is read before `resolveName`'s names.
   */
  words?: LanguageWords;
  /** A viewer's models, for ChimeraX's `#1`; without them it is an error. */
  models?: SceneModels;
  /** The selection of a viewer, for ChimeraX's `sel`. */
  selection?(): Expression;
  /** A MolQL symbol an application added (a property's, by its id), for MolScript that calls it. */
  getSymbol?(name: string): MSymbol | undefined;
}

/** The structures that are open, by their numbers. A text is compiled for one of them: another's number is nothing there. */
export interface SceneModels {
  readonly list: readonly {
    readonly number: number;
    readonly name: string;
    /** What is under it (`#1.2`): the structures its file was opened as, or the file's models that it shows. */
    readonly submodels: ReadonlySet<number>;
    /** What is under it are structures, by their places: one may be all that is left. */
    readonly areStructures?: boolean;
    /** How many models its file has, where it shows one of them. */
    readonly of?: number;
  }[];
  /** What opens a file's models apart, each a structure of its own: "Open all models". */
  readonly apart?: string;
  /** The one it is compiled for. */
  readonly current: number;
  /** Its place among those of its number, where it is one of several (`#1.2`): then no model of the file is asked for. */
  readonly submodel?: number;
}

export type Transpiler = (source: string, options?: TranspileOptions) => Expression;

export const Transpiler = (source: string) => Expression;
