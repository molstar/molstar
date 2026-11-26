/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one addressing type and what reads it (plugin › Targets): `Target`, its address forms, the keyword and language
// registries' entries, a resolution's shape. Plain JSON: what a command takes, an event carries, a component holds and
// a session stores.

import type { StructureElement } from '@molstar/model/model/structure/structure/element';

/** A scene node's id: the engine cell's ref. */
export type Ref = string;

/** A MolScript expression (plain JSON). */
export type ScriptExpression = { readonly head: unknown; readonly args?: unknown } | string | number | boolean;

/** A composed query language: the built-in MolScript and what features add. */
export type QueryLanguage = 'molscript' | 'pymol' | 'vmd' | 'jmol' | (string & {});

/** Exact atoms of one structure version (the engine's bundle). */
export type ElementBundle = StructureElement.Bundle;

/** What a target names in a structure (plugin › Targets). */
export type Address =
  | { readonly all: true }
  /** The live selection, resolved at run time. */
  | { readonly selection: true }
  /** A keyword of the registry: 'protein', 'ligand', 'water', an extension's. */
  | { readonly keyword: string }
  /** 'A:12-40.CA', 'A:12, B:30-35', '2' (an entity); author numbering unless `label`. */
  | { readonly address: string; readonly numbering?: 'auth' | 'label' }
  | { readonly query: string; readonly language: QueryLanguage }
  /** A query already compiled. */
  | { readonly expression: ScriptExpression }
  /** Exact atoms of one structure version: nothing in a structure of another hash. */
  | { readonly bundle: ElementBundle; readonly structureHash?: string }
  /** A scene node: its component's target, or the whole structure. */
  | { readonly node: Ref }
  | { readonly combine: 'union' | 'intersect' | 'subtract'; readonly of: readonly Address[] }
  | { readonly around: Address; readonly radius: number; readonly wholeResidues?: boolean }
  /** The current selection or focus, read at resolution. */
  | { readonly live: 'selection' | 'focus' };

/** The one addressing type. */
export interface Target {
  /** Scene node ids; default 'current' (plugin › Scene › Current structures). */
  readonly structures?: 'current' | readonly Ref[];
  readonly select: Address;
}

/** A `Target`, or one of its text forms read by the target reader. */
export type TargetInput = Target | string;

export interface Counts {
  readonly atoms: number;
  readonly residues: number;
  readonly chains: number;
}

/** A target resolved per structure in scope (plugin › Targets › Resolution). */
export interface ResolvedTarget {
  readonly target: Target;
  /** The canonical key: equal targets resolve once. */
  readonly key: string;
  /** Each structure with what it holds (structures it selects nothing in are left out). */
  readonly byStructure: ReadonlyMap<Ref, { readonly bundle: ElementBundle; readonly count: Counts }>;
  readonly count: Counts;
  /** Which rule chose the structures. */
  readonly rule: 'named' | 'focused' | 'selection' | 'visible';
}

/** A keyword of the registry (`StructFeature.targets.keywords`). */
export interface TargetKeyword {
  readonly name: string;
  readonly description: string;
  readonly expression: ScriptExpression;
}

/** What a language's `compile` is told: names its text may use besides its words (named selections). */
export interface QueryCompileOptions {
  resolveName?(name: string): ScriptExpression | undefined;
}

/** A composed query language (`StructFeature.targets.languages`). */
export interface QueryLanguageEntry {
  readonly id: QueryLanguage;
  readonly title: string;
  /** The text compiled, never run; an error with its offset in the text where the parser says it. */
  compile(
    text: string,
    options?: QueryCompileOptions,
  ): { readonly expression: ScriptExpression } | { readonly error: string; readonly offset?: number };
}

/** Levels a pick is normalized to. */
export type Granularity =
  | 'element'
  | 'residue'
  | 'secondary-structure'
  | 'chain'
  | 'entity'
  | 'model'
  | 'structure'
  | 'operator'
  /** All instances (v5's, Prism's): the level in every instance (symmetry operator) of the structure. */
  | 'element-instances'
  | 'residue-instances'
  | 'chain-instances';

/** The target reader: `plugin.targets` (plugin › Targets). */
export interface TargetReader {
  /** A text form read into a `Target`; a broken query is explained with its position, never run (EC-5). */
  read(text: string, options?: { language?: QueryLanguage }): Target;
  /** Resolved per structure in scope, cached by (canonical key, structure version). */
  resolve(target: TargetInput): ResolvedTarget;
  /** The canonical form: keywords, addresses and queries compiled, unions flattened, bundles sorted. */
  normalize(target: Target): Target;
  /** The text form back, where one exists. */
  print(target: Target): string | undefined;
  /** The composed keywords and languages. */
  readonly keywords: readonly TargetKeyword[];
  readonly languages: readonly QueryLanguageEntry[];
  /** The language of query text that names none (`<language>: <query>` names one). */
  readonly defaultLanguage: QueryLanguage;
}
