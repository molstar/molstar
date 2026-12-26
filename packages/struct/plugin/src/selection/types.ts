/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one addressing type and what reads it (plugin › Targets): `Target`, its address forms, the keyword and language
// registries' entries, a resolution's shape. Plain JSON: what a command takes, an event carries, a component holds and
// a session stores.

import type { CustomProperty } from '@molstar/model/props/common/custom-property';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import type { SceneModels } from '@molstar/struct-query-language/transpilers/transpiler';
import type { LanguageWords } from '@molstar/struct-query-language/transpilers/words';
import type { AddedWord, OwnedWord } from './added-words.js';
import type { Place, PlaceComponent } from './place.js';

/** A scene node's id: the engine cell's ref. */
export type Ref = string;

/** A MolScript expression (plain JSON). */
export type ScriptExpression = { readonly head: unknown; readonly args?: unknown } | string | number | boolean;

/** A composed query language: the built-in MolScript and what features add. */
export type QueryLanguage = 'molscript' | 'pymol' | 'vmd' | 'jmol' | 'chimerax' | (string & {});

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
  /** Each structure's own part; nothing in one that has none. */
  | { readonly per: Readonly<Record<Ref, Address>> }
  | { readonly combine: 'union' | 'intersect' | 'subtract'; readonly of: readonly Address[] }
  | { readonly around: Address; readonly radius: number; readonly wholeResidues?: boolean }
  /** The current selection or focus, read at resolution. */
  | { readonly live: 'selection' | 'focus' };

/** The one addressing type. */
export interface Target {
  /** Scene node ids; default 'current' (plugin › Scene › Current structures). */
  readonly structures?: 'current' | readonly Ref[];
  readonly select: Address;
  /**
   * What the person called it, when a compiled form is all the target holds (a script's selection as written: `resn
   * REA`): the words a step says (plugin › History › Step labels); never read to resolve it.
   */
  readonly label?: string;
}

/** MolQL as `MolScriptBuilder` gives it: `MS.struct.generator.atomGroups({ 'residue-test': … })`. */
export type MolQL = Expression.Apply;
export interface Around {
  readonly around: Where;
  /** In Å; whole residues. The place itself is in it. */
  readonly radius: number;
}
/**
 * Where: a text (`ligand`, `water`, `protein`, `helix`, `chain A and resi 45-60`), a place, what is around one, MolQL,
 * or a list of those.
 */
export type Where = string | Place | PlaceComponent | Around | MolQL | readonly Where[];

/** What a command's target may be: a where (plugin › Targets › Places), or a `Target`, told apart by its `select`. */
export type TargetInput = Target | Where;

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
  /**
   * Its expression reads the selection (`MS.internal.generator.current()`, v5's `referencesCurrent`): a live form, the
   * selection read when resolved (each structure's as v5's current) or stored (`snapshot`).
   */
  readonly ofSelection?: boolean;
  /** Its expression follows what is loaded (an added function's values): compiled for each structure apart. */
  readonly perStructure?: boolean;
  /**
   * What its expression reads that a structure attaches first (v5's `ensureCustomProperties`: `helix`, `sheet` the
   * computed secondary structure): run by `prepare` on a command's async path, before it resolves.
   */
  readonly ensure?: (ctx: CustomProperty.Context, structure: Structure) => Promise<void>;
}

/** What a language's `compile` is told: names its text may use besides its words (named selections). */
export interface QueryCompileOptions {
  resolveName?(name: string): ScriptExpression | undefined;
  /** The words added to it (plugin › Targets › Added words). */
  words?: LanguageWords;
  /** What is open, by its numbers (ChimeraX's `#1`), and which of them it is compiled for. */
  models?: SceneModels;
  /** The selection in the structure it is compiled for (ChimeraX's `sel`). */
  selection?(): ScriptExpression;
}

/** A composed query language (`StructFeature.targets.languages`). */
export interface QueryLanguageEntry {
  readonly id: QueryLanguage;
  readonly title: string;
  /** The text compiled, never run; an error with its offset in the text where the parser says it. */
  compile(
    text: string,
    options?: QueryCompileOptions,
  ):
    | { readonly expression: ScriptExpression }
    | {
        readonly error: string;
        readonly offset?: number;
        /** The word nothing has, and whether it stands where a value is compared. */
        readonly unknown?: { readonly word: string; readonly compared: boolean };
      };
  /**
   * What a text reads that each structure has apart, by its look: the structures' numbers, or the selection. It is then
   * compiled for each structure, where it is resolved or stored.
   */
  perStructure?(text: string): 'numbers' | 'selection' | undefined;
  /** Its own words, lower case: none of them can be added (`StructFeature.words`). */
  readonly words?: ReadonlySet<string>;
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
  /** All instances (v5's): the level in every instance (symmetry operator) of the structure. */
  | 'element-instances'
  | 'residue-instances'
  | 'chain-instances';

/** The kinds a selection holds, one part per scene node (plugin › Selection › A selection of any kind). */
export type SelectionKind = 'structure' | 'volume' | 'shape' | 'particles';
/** A node's kind other than a structure's: its part is a `NodePart`. */
export type NodeKind = Exclude<SelectionKind, 'structure'>;
/** A volume's levels: its cells, its segmentation's segments, the whole volume. */
export type VolumeLevel = 'cell' | 'segment' | 'whole-volume';
/** A shape's levels: its groups, every group of an instance, the whole shape. */
export type ShapeLevel = 'group' | 'instance' | 'whole-shape';
/** A particle list's levels: its particles, the whole list. */
export type ParticlesLevel = 'particle' | 'whole-list';
export type NodeLevel = VolumeLevel | ShapeLevel | ParticlesLevel;
/** What a click selects, one level kept per kind (`selection.set-granularity { kind, level }`). */
export interface SelectionLevels {
  readonly structure: Granularity;
  readonly volume: VolumeLevel;
  readonly shape: ShapeLevel;
  readonly particles: ParticlesLevel;
}

/** Indices as plain JSON: each an index or an inclusive range `[from, to]`. */
export type IndexRanges = readonly (number | readonly [number, number])[];

/**
 * A part of a scene node that is not a structure (a volume's, a shape's, a particle list's), as plain JSON: what a
 * command takes and a pick gives. Its kind is the node's; none of `cells`, `segments`, `groups`, `particles`: the whole
 * node. A target addresses atoms only: a part is never a `Target` (plugin › Selection › A selection of any kind).
 */
export interface NodePart {
  readonly node: Ref;
  /** A volume's cells. */
  readonly cells?: IndexRanges;
  /** A segmented volume's segments. */
  readonly segments?: IndexRanges;
  /** A shape's groups. */
  readonly groups?: IndexRanges;
  /** A particle list's particles. */
  readonly particles?: IndexRanges;
  /** The instances (a volume's or a shape's copies) the indices are in; none: every one. */
  readonly instances?: IndexRanges;
}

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
  /**
   * A text that reads back to exactly the target's atoms now, for what `print` has none for (a pick's exact atoms):
   * `A:12`, `A (ASM-2):12.CA`, `label:B:7`, a structure named before it only where the text alone reads others too.
   * Undefined where no address says it.
   */
  addressOf(target: TargetInput): string | undefined;
  /**
   * A place given as data (`{ chain: 'A', residue: 45 }`, or MolViewSpec's names) as a target: what an event's `place()`
   * says goes back in by it (plugin › Targets › Places). One it cannot read is refused (`struct.target.invalid-place`).
   */
  place(place: Place | PlaceComponent): Target;
  /** A short name: "HOH 333 · Chain A", "CA · ARG 111 [108 sequence] · Chain A", several residues in the selection's words. */
  nameOf(target: TargetInput): string;
  /** The composed keywords and languages. */
  readonly keywords: readonly TargetKeyword[];
  readonly languages: readonly QueryLanguageEntry[];
  /**
   * Adds words to the languages and the commands (plugin › Targets › Added words), all or none; a word `owner` added
   * before is replaced. Wait for it before a text uses one; it gives back what takes them out. What is drawn stays as it is.
   */
  addWords(owner: string, words: readonly AddedWord[]): Promise<() => void>;
  /** The words added, by whom. */
  readonly words: readonly OwnedWord[];
  /** The language of query text that names none (`<language>: <query>` names one). */
  readonly defaultLanguage: QueryLanguage;
}
