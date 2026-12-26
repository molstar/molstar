/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An extension's viewer part and the one list of places it and the default UI use, each a contract (what it gives, what
// the default UI draws, its lifecycle); the one editor registry. Follows the extensions design (The places), the
// composition design (The viewer spec, closed places) and the commands design (Parameter UI everywhere).

import type { ReadonlyState } from '@molstar/core/reactive';
import type { ViewRenderer } from '@molstar/ui/dom';
import type { CommandFieldView, CommandFormView } from '@molstar/ui/commands/command-menu/types';
import type { IconName } from '@molstar/ui/components/icon/icon';
import type { LabelProvider, Ref, StructPlugin, StructView, Target } from '@molstar/struct-plugin';

/** What every place's view gets beside its own context. */
export interface PlaceContext {
  readonly plugin: StructPlugin;
}

/**
 * A row of a structure's "Other" group; `opens` names the view it has elsewhere by its open command (an async one
 * allowed). `when` may be a state, followed (EC-40).
 */
export interface SceneOtherRowPlace<M = Readonly<Record<string, unknown>>> {
  place: 'scene-other-row';
  id: string;
  when?(ctx: PlaceContext & { structure: Ref; models: M }): boolean | ReadonlyState<boolean>;
  label: string;
  icon?: IconName;
  /** A reactive description line. */
  line?(ctx: PlaceContext & { structure: Ref }): ReadonlyState<string>;
  /** What turning it on does ("Computed here with ANVIL"). */
  about?: string;
  /** The eye, one press from off to shown: its state, what runs first and what the row says meanwhile. */
  eye?: {
    shown?(ctx: PlaceContext & { structure: Ref }): ReadonlyState<boolean>;
    command: string;
    working?: string;
    first?: { command: string; ready?(ctx: PlaceContext & { structure: Ref }): boolean };
    args?(ctx: PlaceContext & { structure: Ref }, visible: boolean): object;
  };
  /** The scene node the row stands for. */
  node?(ctx: PlaceContext & { structure: Ref }): ReadonlyState<Ref | undefined>;
  /** Its open command, the Open button's and the inspector's primary action's title ("Open the PAE plot"). */
  opens?: { command: string; title: string; args?(ctx: PlaceContext & { structure: Ref }): object };
  /** The folded body; `edit` a debounced command run, cancelled when the body unmounts (EC-224). */
  view?: ViewRenderer<PlaceContext & { structure: Ref; edit(command: string, args: object, ms?: number): void }>;
}

export interface InspectorSectionPlace {
  place: 'inspector-section';
  id: string;
  title: string;
  when(node: Ref): boolean;
  view: ViewRenderer<PlaceContext & { node: Ref }>;
}

/** In the rightmost panel's place, or floating over the canvas; never a third column. */
export interface StagePanePlace {
  place: 'stage-pane';
  id: string;
  title: string;
  icon: IconName;
  when?(plugin: StructPlugin): boolean;
  /** The structure it is about: its picker's choice. */
  view: ViewRenderer<PlaceContext & { view: StructView | undefined; structure: Ref | undefined }>;
}

export interface CardPlace {
  place: 'card';
  id: string;
  title: string;
  command: string;
  view: ViewRenderer<PlaceContext>;
}

export interface CanvasOverlayPlace {
  place: 'canvas-overlay';
  id: string;
  corner: 'top-left' | 'top-right' | 'bottom-left' | 'bottom-right';
  when?(plugin: StructPlugin): boolean;
  view: ViewRenderer<PlaceContext & { view: StructView }>;
}

/** Claims canvas clicks from `tool.set` to `tool.clear`; a tool's clicks never change the selection. */
export interface ToolModePlace {
  place: 'tool-mode';
  id: string;
  /** What `tool.set` names. */
  tool: string;
  cursor: string;
  hint: string;
  icon: IconName;
  onPick(target: Target, ctx: PlaceContext): void;
}

/** Rows of the atom menu, under its heading row (the target's label), after the built-in ones. */
export interface AtomMenuPlace {
  place: 'atom-menu';
  id: string;
  rows: readonly { label: string; when(target: Target): boolean; command: string; args?(target: Target): object }[];
}

/** A side of the export card's Image | Animation; the frame shared. */
export interface ExportOutputPlace {
  place: 'export-output';
  id: string;
  title: string;
  command: string;
  /** The encoder's constraints: the card refuses a request before Render. */
  constraints?: { evenSize?: boolean; alpha?: boolean; maxFrames?: number };
  view: ViewRenderer<PlaceContext & { frame: { width: number; height: number; crop?: object } }>;
}

export interface ExportSectionPlace {
  place: 'export-section';
  id: string;
  title: string;
  command: string;
  needsCanvas: boolean;
  view: ViewRenderer<PlaceContext>;
}

export interface HomeImportPlace {
  place: 'home-import';
  id: string;
  title: string;
  commands: readonly string[];
  view: ViewRenderer<PlaceContext>;
}

export interface LoadOptionPlace {
  place: 'load-option';
  id: string;
  formats: readonly string[];
  /** A load form's extra fields, by command id. */
  fields?: Readonly<Record<string, ViewRenderer<PlaceContext>>>;
}

/**
 * On the rail while `when` holds; always without one. Its own label is the tab's tooltip. Id `<owner>.tab.<name>`;
 * `viewerSpec.tabs` orders it.
 */
export interface RailTabPlace {
  place: 'rail-tab';
  id: string;
  icon: IconName;
  label: string;
  /** The rail's part: 'strip' (default) or the foot (History, Settings, Help); 'head' above the strip. */
  rail?: 'head' | 'strip' | 'foot';
  when?(plugin: StructPlugin): boolean;
  openOnAppearance?: boolean;
  view: ViewRenderer<PlaceContext>;
}

export interface PalettePrefixPlace {
  place: 'palette-prefix';
  id: string;
  prefix: string;
  rows(text: string, ctx: PlaceContext): readonly { title: string; command: string; args?: object }[];
}

export interface SequenceTrackPlace {
  place: 'sequence-track';
  id: string;
  /** A Seq* track provider, by id. */
  provider: string;
  legend?: ViewRenderer<PlaceContext>;
  coloring?: string;
}

/** Keyed by its provider's `id` (`core.residue`, `ext:pdbe.validation`): an override names that. */
export interface LabelLinePlace {
  place: 'label-line';
  provider: LabelProvider;
}

export interface SettingsSectionPlace {
  place: 'settings-section';
  id: string;
  title: string;
  when?(plugin: StructPlugin): boolean;
  view: ViewRenderer<PlaceContext>;
}

/** A folded section of the Selection tab or the Canvas card. */
export interface SectionPlace {
  place: 'selection-section' | 'canvas-section';
  id: string;
  title?: string;
  view: ViewRenderer<PlaceContext>;
}

/** A part of the scene-tree rows `when` holds for: an eye, a badge, a value. */
export interface SceneRowPartPlace {
  place: 'scene-row-part';
  id: string;
  when(node: Ref): boolean;
  view: ViewRenderer<PlaceContext & { node: Ref }>;
}

/** Rows of the selection summary's menu ("12 residues ▾"), before More in Selection. */
export interface SummaryMenuPlace {
  place: 'summary-menu';
  id: string;
  rows: readonly { label: string; when(target: Target): boolean; command: string; args?(target: Target): object }[];
}

/**
 * Rows of a node's menu and its inspector's, after the built-in ones; `kinds` puts one on other rows of Scene (a group's,
 * a section's), `common` in the inspector's bar.
 */
export interface NodeMenuPlace {
  place: 'node-menu';
  id: string;
  kinds?: readonly string[];
  common?: number;
  rows: readonly { label: string; when(node: Ref): boolean; command: string; args?(node: Ref): object }[];
}

/**
 * An item of the canvas toolbar, in the pill or under More: a command with a face, a menu of commands, or its own
 * view. `viewerSpec.toolbar` orders it.
 */
export interface CanvasToolbarPlace {
  place: 'canvas-toolbar';
  id: string;
  title?: string;
  command?: string;
  menu?: readonly string[];
  /** Groups are told apart by hairlines in the pill. */
  group?: string;
  /** 'pill' (default), or under More. */
  where?: 'pill' | 'more';
  view?: ViewRenderer<PlaceContext>;
}

/**
 * The one list of places, the default UI's parts and an extension's alike (registry entries and editors are their own
 * entries).
 */
export type PlaceContribution =
  | SceneOtherRowPlace
  | InspectorSectionPlace
  | StagePanePlace
  | CardPlace
  | CanvasOverlayPlace
  | ToolModePlace
  | AtomMenuPlace
  | ExportOutputPlace
  | ExportSectionPlace
  | HomeImportPlace
  | LoadOptionPlace
  | RailTabPlace
  | PalettePrefixPlace
  | SequenceTrackPlace
  | LabelLinePlace
  | SettingsSectionPlace
  | SectionPlace
  | SceneRowPartPlace
  | SummaryMenuPlace
  | NodeMenuPlace
  | CanvasToolbarPlace;

/** A scene "Other" row with its extension's models typed. */
export declare function sceneOtherRow<M = Readonly<Record<string, unknown>>>(
  row: Omit<SceneOtherRowPlace<M>, 'place' | 'label'> & { label?: string },
): SceneOtherRowPlace;

/**
 * The one editor registry, looked up in order: by command (its own form), by provider (a quick view and/or an editor:
 * `representation:<name>`, `color-theme:<name>`, `volume-representation:<name>`, `custom-property:<name>`,
 * `preset:<id>`, `animation:<name>`), by field format (`color`, `target`, `node`, `file`), by param type.
 */
export type EditorContribution =
  | { by: 'command'; command: string; form: CommandFormView }
  | {
      by: 'provider';
      provider: string;
      quick?: ViewRenderer<PlaceContext & { values: object }>;
      editor?: ViewRenderer<PlaceContext & { values: object; set(path: string, value: unknown): void }>;
    }
  | { by: 'format'; format: string; view: CommandFieldView }
  | { by: 'type'; type: string; view: ViewRenderer<PlaceContext & { value: unknown; set(value: unknown): void }> };

/** An inline renderer for a description's image form (`![](!color-swatch=#e66)`). */
export interface MarkdownRendererContribution {
  key: string;
  render(args: Readonly<Record<string, string>>, ctx: PlaceContext): Node;
}

/** `@molstar/<ext>/struct-viewer`: the extension's viewer part. */
export interface StructViewerExtension {
  /** The same id as its `StructExtension`; a viewer part whose plugin part is missing fails creation. */
  id: string;
  places?: readonly PlaceContribution[];
  editors?: readonly EditorContribution[];
  /** Own forms by command id. */
  forms?: Readonly<Record<string, CommandFormView>>;
  markdown?: readonly MarkdownRendererContribution[];
}

/** A viewer part loaded when its UI first shows. */
export interface LazyStructViewerExtension {
  id: string;
  /** Its Scene other rows declared before its code loads: drawn as their label, a placeholder and Retry. */
  stub: { places: Pick<SceneOtherRowPlace, 'place' | 'id' | 'label' | 'icon' | 'when'>[] };
  load(): Promise<StructViewerExtension>;
}
