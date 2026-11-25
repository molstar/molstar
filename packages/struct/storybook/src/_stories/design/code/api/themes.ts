/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Themes as providers with painted previews computed headless; the data palette in the scene; style layers as
// plugin-owned nodes over targets; the looks model. Follows the themes design (with the canvas design's look by view and
// the plugin-context design's `looks` and `registries` rows).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CanvasLook } from './canvas.js';
import type { StyleLayerKind } from './commands.js';
import type { PaletteName } from './config.js';
import type { Ref, Target } from './target.js';

/** What a theme is asked about: the structures a target touches. */
export interface ThemeTarget {
  structures: readonly Ref[];
  target?: Target;
}

export interface Legend {
  kind: 'categorical' | 'gradient' | 'bands';
  items: readonly { label: string; color: number }[];
}

/** A color theme as the plugin sees it; size themes wait for the engine's size layer (F-REPR-12). */
export interface ThemeInfo {
  kind: 'color';
  name: string;
  label: string;
  /** The picker's groups: Chain and entity, Residue, Atom, Quality, … */
  category: string;
  description?: string;
  /** Drawn by the one form; provider key `color-theme:<name>`. */
  params(target: ThemeTarget): PD.Params;
  /** The engine's `isApplicable`, per structure the target touches. */
  applies(target: ThemeTarget): boolean;
  legend(target: ThemeTarget, values: PD.Values): Legend | undefined;
  /** Custom properties it attaches (fetched or computed). */
  needs?: readonly string[];
}

/** A painted preview: the colors a theme gives a sample of this structure, in sequence order. */
export interface ThemePreview {
  colors: readonly number[];
  state: 'ready' | 'placeholder';
  /** "needs <property>": no fetch for a preview. */
  needs?: string;
}

/** `plugin.models.themes`: the composed themes, what applies, painted previews (cached by version and params). */
export interface ThemesModel {
  readonly catalog: ReadonlyState<readonly ThemeInfo[]>;
  /** Every structure, some (listed under "Applies to some", with the count), or none (absent). */
  applies(target: ThemeTarget, name: string): ReadonlyState<'all' | { some: number } | 'none'>;
  preview(structure: Ref, theme: { kind: 'color'; name: string; params?: object }): Promise<ThemePreview>;
}

/** A style layer: `struct:layer` under the structure's `looks` node; committed, undone, saved. */
export interface StyleLayer {
  ref: Ref;
  kind: StyleLayerKind;
  target: Target;
  /** A color, an opacity, a strength; `clear` removes earlier layers of its kind from its target. */
  value: unknown;
  /** A component: narrows it to that component's representations. */
  scope?: Ref;
  /** "matches nothing" after a structure change: kept, never deleted silently. */
  matches: 'some' | 'nothing';
}

/** `plugin.models.looks`: per view the canvas look; the data palette; style layers per structure. */
export interface LooksModel {
  canvas(viewId?: string): ReadonlyState<CanvasLook>;
  readonly palette: ReadonlyState<PaletteName | readonly number[]>;
  layers(structure: Ref): ReadonlyState<readonly StyleLayer[]>;
}

/** `plugin.models.registries`: representation and volume-representation providers for forms and pickers. */
export interface RegistriesModel {
  readonly representations: ReadonlyState<
    readonly { name: string; label: string; params(structure: Ref): PD.Params; applies(structure: Ref): boolean }[]
  >;
  readonly volumeRepresentations: ReadonlyState<readonly { name: string; label: string }[]>;
}
