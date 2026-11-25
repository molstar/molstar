/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One serializable `Target`, its reader and resolver; the live selection, named selections and focus. Follows the
// the selection design (with the commands design's Targets).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ElementBundle, Loci, MolScriptExpression } from './engine.js';

/** A scene node's id: the engine cell's ref (the scene-model design). */
export type Ref = string;

/** What a target names, in a structure. Plain JSON. */
export type Address =
  | { all: true }
  /** The live selection, resolved at run time. */
  | { selection: true }
  /** A keyword of the registry: 'protein', 'ligand', 'water', an extension's. */
  | { keyword: string }
  /** 'A:12-40.CA', 'A:12, B:30-35', '2' (an entity); author numbering unless `label`. */
  | { address: string; numbering?: 'auth' | 'label' }
  | { query: string; language: QueryLanguage }
  /** A query already compiled. */
  | { expression: MolScriptExpression }
  /** Exact atoms of one structure version. */
  | { bundle: ElementBundle; structureHash: string }
  /** A scene node: its component's target, or the whole structure. */
  | { node: Ref }
  | { combine: 'union' | 'intersect' | 'subtract'; of: readonly Address[] }
  | { around: Address; radius: number; wholeResidues?: boolean }
  /** The current selection or focus, read at resolution. */
  | { live: 'selection' | 'focus' };

/** A composed query language; the built-ins and any an extension adds. */
export type QueryLanguage = 'molscript' | 'pymol' | 'vmd' | 'jmol' | (string & {});

/** The one addressing type: what a command takes, an event carries, a component holds, a session stores. */
export interface Target {
  /** Scene node ids; default 'current' (the current structures, the scene-model design). */
  structures?: 'current' | readonly Ref[];
  select: Address;
}

/**
 * What a target param accepts: a `Target`, or one of its text forms (`selection`, `ligand`, `A:12-40`, `@<node>`, a
 * query in the default language), read into a `Target` by the target reader.
 */
export type TargetInput = Target | string;

export interface Counts {
  atoms: number;
  residues: number;
  chains: number;
}

/** A target resolved per structure in scope, cached by (canonical key, structure version). */
export interface ResolvedTarget {
  readonly target: Target;
  readonly key: string;
  readonly byStructure: ReadonlyMap<Ref, { bundle: ElementBundle; count: Counts }>;
  readonly count: Counts;
  /** Which rule chose the structures (the scene-model design, current structures). */
  readonly rule: 'named' | 'focused' | 'selection' | 'visible';
}

/** `plugin.targets`: read text into targets, resolve them, print them back. */
export interface TargetReader {
  /** A text form read into a `Target`; a broken query is explained with its position, never run. */
  read(text: string, options?: { language?: QueryLanguage }): Target;
  resolve(target: TargetInput): ResolvedTarget;
  /** The canonical form: keywords and addresses compiled, unions flattened, bundles sorted. */
  normalize(target: Target): Target;
  /** The text form back, where one exists. */
  print(target: Target): string | undefined;
  /** The composed keywords (the built-in set and each feature's `targets.keywords`). */
  readonly keywords: readonly TargetKeyword[];
  /** The composed languages (MolScript, and `QueryLanguages`' PyMOL, VMD and Jmol when composed). */
  readonly languages: readonly QueryLanguageEntry[];
}

/** A keyword of the registry (`StructFeature.targets.keywords`). */
export interface TargetKeyword {
  name: string;
  description: string;
  expression: MolScriptExpression;
}

/** What a language's `compile` is told: names its text may use besides its words (named selections). */
export interface QueryCompileOptions {
  resolveName?(name: string): MolScriptExpression | undefined;
}

/** A composed query language (`StructFeature.targets.languages`). */
export interface QueryLanguageEntry {
  id: QueryLanguage;
  title: string;
  /** The text compiled, never run; an error carries its offset in the text where the parser says it. */
  compile(
    text: string,
    options?: QueryCompileOptions,
  ): { expression: MolScriptExpression } | { error: string; offset?: number };
}

/** Levels a pick is normalized to (the interaction design, Granularity). */
export type Granularity =
  | 'element'
  | 'residue'
  | 'secondary-structure'
  | 'chain'
  | 'entity'
  | 'model'
  | 'structure'
  | 'operator';

/** An entry of the selection history: what the selection was before it was replaced or cleared. */
export interface SelectionEntry {
  target: Target;
  label: string;
  count: Counts;
}

/** A committed query, by name, in the session's `selections` level. */
export interface NamedSelection {
  name: string;
  target: Target;
}

/** `plugin.models.selection`: the live selection (view state: never saved, never an undo step). */
export interface SelectionModel {
  readonly byStructure: ReadonlyState<ReadonlyMap<Ref, { bundle: ElementBundle; count: Counts }>>;
  readonly summary: ReadonlyState<{ label: string; count: Counts; structures: readonly Ref[] }>;
  /** The order of additions, newest last (measurements, superposition). */
  readonly additions: ReadonlyState<readonly Target[]>;
  /** What a click selects. */
  readonly granularity: ReadonlyState<Granularity>;
  /** The canvas's click mode (the ux-principles design, 2). */
  readonly mode: ReadonlyState<'interact' | 'select'>;
  /** Where Shift+click extends from; none: a plain add. */
  readonly lastPicked: ReadonlyState<Target | undefined>;
  /** The selection history, newest first, bounded by `config.selection.historySize`. */
  readonly previous: ReadonlyState<readonly SelectionEntry[]>;
  /** The session's named selections. */
  readonly named: ReadonlyState<readonly NamedSelection[]>;
  /** The selection as a target: an address list, else bundles. */
  asTarget(): Target;
}

export interface FocusOptions {
  surroundings: number;
  showInteractions: boolean;
  dimRest: boolean;
  frame: boolean;
}

/** `plugin.models.focus`: transient, never saved and never undone. */
export interface FocusModel {
  readonly current: ReadonlyState<{ target: Target; options: FocusOptions } | undefined>;
  /** Recent foci, newest first, bounded by `config.focus.history.limit`. */
  readonly history: ReadonlyState<readonly Target[]>;
}

/** The text form back (the selection design: `printTarget(t)`). */
export declare function printTarget(target: Target): string | undefined;

/** The canonical form and its key: equal targets resolve once. */
export declare function normalizeTarget(target: Target): { target: Target; key: string };

/**
 * `@molstar/struct-plugin/loci`: the one entry that imports `@molstar/model`. Takes the plugin, whose structures the
 * resolved bundles name.
 */
export declare function toLoci(plugin: { readonly targets: TargetReader }, resolved: ResolvedTarget): Loci;
