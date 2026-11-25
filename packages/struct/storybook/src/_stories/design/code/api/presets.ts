/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A preset as pure data out (facts and params to nodes), applied as one patch with a mode; the registry; wrapped
// engine presets; saved presets. Follows the presets design (with the commands design's `structure.apply-preset` and
// `preset.*`).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { Node } from '@molstar/core/repr/tree';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructIssue } from './reporting.js';
import type { Ref, Target } from './target.js';

/** `keep-mine` (the default, `config.presets.applyMode`), `replace`, `add`. */
export type PresetApplyMode = 'keep-mine' | 'replace' | 'add';

/** A structure's facts, computed once per structure and cached: what a pure `build` reads, never the engine. */
export interface StructureFacts {
  atoms: number;
  residues: number;
  polymerGaps: number;
  entityKinds: readonly string[];
  hasCarbohydrates: boolean;
  hasConfidence: boolean;
  spaceGroup?: string;
  models: number;
  mesoscale: boolean;
}

/** A preset's result node: components (a query, a label, tags) with their representations, as `repr` nodes. */
export type PresetNode = Node;

export interface PresetResult {
  nodes: readonly PresetNode[];
  /** What the view does after (a view effect, not undone). */
  view?: { focus?: Target; camera?: 'reset' | 'keep' };
  /** "no ligand found": said, not failed. */
  issues?: readonly StructIssue[];
}

export interface StructPreset<P extends PD.Params = PD.Params> {
  /** 'atomic-detail', 'ext:anvil-membrane'. */
  id: string;
  kind: 'hierarchy' | 'representation';
  title: string;
  description?: string;
  /** The menu's grouping (Basic, Surfaces, Quality, …). */
  group?: string;
  /** The menu row's picture: an icon name, or a painted thumbnail (a data URL or an asset). */
  icon?: string;
  thumbnail?: string;
  /** Adds beside what is there, never replaces (a membrane, a quality look). */
  adds?: boolean;
  /** A provider in the editor registry (`preset:<id>`). */
  params(facts: StructureFacts): P;
  /** False or a reason: listed greyed with it. */
  applies?(facts: StructureFacts): boolean | string;
  /** Pure: no engine, no effects. A wrapped engine preset has none. */
  build?(facts: StructureFacts, values: PD.Values<P>): PresetResult;
  /** The rule of a preset that applies another (`auto`): the chosen preset's id and params. */
  choose?(facts: StructureFacts, values: PD.Values<P>): { id: string; params?: object };
  /** An engine preset applied for real (no hover preview, no dry run). */
  wrapped?: boolean;
}

export interface PresetInfo {
  id: string;
  kind: 'hierarchy' | 'representation';
  title: string;
  group?: string;
  icon?: string;
  thumbnail?: string;
  wrapped: boolean;
  adds: boolean;
  /** Saved presets: the person's (storage) or the app's. */
  saved?: 'person' | 'app';
}

/** `plugin.models.presets`. */
export interface PresetsModel {
  readonly catalog: ReadonlyState<readonly PresetInfo[]>;
  readonly saved: ReadonlyState<readonly PresetInfo[]>;
  /** The structure's `appliedPreset`. */
  applied(structure: Ref): ReadonlyState<{ id: string; params: unknown } | undefined>;
  /** True, or the reason. */
  applies(structure: Ref, id: string): ReadonlyState<true | string>;
  /** Pure presets only. */
  build(structure: Ref, id: string, params?: unknown): PresetResult;
}

/** The presets' common params: hydrogens, quality, the theme (global, carbon and symmetry colors), focus. */
export declare const CommonPresetParams: {
  ignoreHydrogens: PD.BooleanParam;
  quality: PD.Select<'auto' | 'medium' | 'high' | 'highest' | 'low' | 'lowest'>;
  theme: PD.Group<{ global: string | undefined; carbon: string; symmetry: string; focus: string }>;
};

/** A component node of a preset's result: its target written as a query (a keyword or an expression). */
export declare function component(query: string, label: string, representations: readonly PresetNode[]): PresetNode;

/** A representation node of a preset's result: a type with its theme's params. */
export declare function repr(type: string, params?: Record<string, unknown>): PresetNode;
