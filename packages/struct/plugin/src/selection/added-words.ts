/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Words added from outside (plugin › Targets › Added words): a name for a selection, a value a residue has, a command.
// An extension lists them (`words`), a page adds them (`plugin.targets.addWords`); every composed language reads them
// (`TranspileOptions.words`), the command language runs the commands. What one selects is written as plain MolQL when a
// text is read: what is drawn, saved or exported from it needs no word, and nothing is kept on a model or in a table
// two viewers share. The types; what adds and reads them is `word-registry.ts`, loaded with the first word.

import type { StructPlugin } from '../plugin.js';
import type { QueryLanguage, ScriptExpression } from './types.js';

/** What every added word has. */
export interface Word {
  /** Letters, digits and `_`, a letter first; read in any case. */
  readonly name: string;
  /** One line: what completion and `help` say. */
  readonly about: string;
  readonly aliases?: readonly string[];
  /** Texts that use it, each read when the word is added (a command's: when the command language loads). */
  readonly examples?: readonly string[];
  /** The languages it is read in; every one without it. */
  readonly languages?: readonly QueryLanguage[];
}

/** A residue as a function word is given it: MolViewSpec's names. */
export interface WordResidue {
  readonly entry_id: string;
  readonly label_entity_id: string;
  readonly label_asym_id: string;
  readonly auth_asym_id: string;
  /** Undefined where it has no place in the sequence (a ligand, water). */
  readonly label_seq_id: number | undefined;
  readonly auth_seq_id: number;
  readonly pdbx_PDB_ins_code: string;
  readonly label_comp_id: string;
}

/**
 * A row of `values`: a residue, `{ chain: 'A', residue: 45 }` in the author's numbers (`'52A'` with its insertion code;
 * `atom` for one atom's value), or MolViewSpec's names (`auth_asym_id`, `label_seq_id`, …), never mixed. No chain: any.
 */
export type WordRow = Readonly<Record<string, unknown>>;

export type WordValue = number | string | boolean | null | undefined;

/** An argument's kind where it must be given; a number, a boolean or `{ text }` is its default. */
export type WordArg = 'selection' | 'number' | 'text' | 'color' | number | boolean | { readonly text: string };

/** What a command written as a function may use: the run it stands in, with that run's rights and its one step. */
export interface WordRunContext {
  readonly commands: Pick<StructPlugin['commands'], 'run'>;
  readonly models: StructPlugin['models'];
  readonly targets: Pick<StructPlugin['targets'], 'read' | 'resolve' | 'nameOf'>;
  /** Fires when the run is stopped. */
  readonly signal: AbortSignal;
}

export type WordRunFunction = (
  args: Readonly<Record<string, any>>,
  plugin: WordRunContext,
) => unknown | Promise<unknown>;

/** A selection by a name: text in `language` (PyMOL's without it), or MolQL. */
export interface SelectWord extends Word {
  readonly select: string | ScriptExpression;
  readonly language?: QueryLanguage;
}
/** A value for each residue (or atom) that a row names, compared in a text: `conservation > 0.8`. */
export interface ValuesWord extends Word {
  readonly values: readonly WordRow[];
  /** The rows' field with the value; `value` without it. */
  readonly field_name?: string;
}
/** The same by a function, of each residue of what is loaded. */
export interface ValueWord extends Word {
  readonly value: (residue: WordResidue) => WordValue;
}
/** A command of the command language: text with `$name` for its arguments, or a function. */
export interface RunWord extends Word {
  readonly args?: Readonly<Record<string, WordArg>>;
  readonly run: string | WordRunFunction;
  readonly language?: QueryLanguage;
}

/** A word added: exactly one of `select`, `values`, `value` and `run`. */
export type AddedWord = SelectWord | ValuesWord | ValueWord | RunWord;

export interface OwnedWord {
  readonly owner: string;
  readonly word: AddedWord;
}
