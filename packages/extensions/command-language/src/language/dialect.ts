/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Diagnostic, Span } from './diagnostics.js';
import type { CompileState } from './env.js';
import type { Dialect, Sel } from './ir.js';
import type { CommandHelp, Compiled, Compiler, ParamSpec } from './table.js';
import type { GivenArg } from './words.js';

// A dialect (_spec §3): how its text splits into commands, and how one compiles. The driver (`script.ts`) is
// the same for all. What a dialect is only called, or looks like, is data (`DialectFacts`), so nothing else asks which
// one it is.

/** What the menu, the Console and the messages say of a dialect. */
export interface DialectFacts {
  /** Its scripts' files. */
  readonly fileExtensions: readonly string[];
  /** Between two arguments. */
  readonly separator: string;
  /** The line that loads a file given with it. */
  load(file: string): string;
  /** A command for the empty field, and two or three for the menu. */
  readonly placeholder: string;
  readonly example: string;
  /** The empty Console's lines. */
  readonly lines: readonly string[];
  /** What loads an entry, and one atom: for messages. */
  readonly entry: string;
  readonly atom: string;
}

const quoted = (name: string) => (/[\s,;"'{}]/.test(name) ? `"${name.replace(/"/g, '')}"` : name);

export const DialectFacts: Readonly<Record<Dialect, DialectFacts>> = {
  pymol: {
    fileExtensions: ['pml'],
    separator: ', ',
    load: (file) => `load ${quoted(file)}`,
    placeholder: 'A PyMOL command: show sticks, resn REA',
    example: 'show sticks, resn HEM · color red, chain A · help',
    lines: ['fetch 1cbs', 'as cartoon', 'show sticks, resn REA', 'color red, chain A', 'zoom resn REA, 5', 'help'],
    entry: 'fetch 1cbs',
    atom: '/1cbs//A/45/CA, or chain A and resi 45 and name CA',
  },
  vmd: {
    fileExtensions: ['tcl', 'vmd'],
    separator: ' ',
    load: (file) => `mol new ${quoted(file)}`,
    placeholder: 'A VMD command: mol addrep top',
    example: 'mol addrep top · mol color Chain · help',
    lines: [
      'mol pdbload 1cbs',
      'mol delrep 0 top',
      'mol representation NewCartoon',
      'mol addrep top',
      'set sel [atomselect top "resname REA"]',
      'help',
    ],
    entry: 'mol pdbload 1cbs',
    atom: 'chain A and resid 45 and name CA',
  },
  chimerax: {
    fileExtensions: ['cxc'],
    separator: ' ',
    load: (file) => `open ${quoted(file)}`,
    placeholder: 'A ChimeraX command: show ligand atoms',
    example: 'show ligand atoms · color /A red · help',
    lines: ['open 1cbs', 'color bychain', 'show ligand :<5', 'color ligand orange', 'view ligand', 'help'],
    entry: 'open 1cbs',
    atom: '/A:45@CA',
  },
};

/** One command of a submission, as split: its name, place and text (the dialect keeps its own parse beside). */
export interface Unit {
  readonly name: string;
  readonly at: Span;
  readonly source: string;
}

export interface DialectImpl {
  readonly id: Dialect;
  /** The table, for help and completion. */
  readonly commands: readonly CommandHelp[];
  split(text: string): { readonly units: readonly Unit[]; readonly diagnostics: readonly Diagnostic[] };
  /** Compiles one unit; throws `ScriptError` for an error, reports warnings through `c`. */
  compile(unit: Unit, c: Compiler): Compiled;
  /** Whether the dialect has the command itself: an added one never takes its place. */
  has(name: string): boolean;
  /** A unit's arguments by an added command's params, as typed. */
  args(unit: Unit, params: readonly ParamSpec[], c: Compiler): ReadonlyMap<string, GivenArg>;
  /** A selection on every structure there is; what an added command's argument is. */
  selection(text: string, state: CompileState, at: Span): Sel;
  /** `0xRRGGBB`; undefined: not a color of the dialect. */
  color(text: string): number | undefined;
  /** A unit that runs another script given with the submission (`@file.pml`, `source file.tcl`): its name. */
  includeOf?(unit: Unit): { readonly name: string; readonly at: Span } | undefined;
}
