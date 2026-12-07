/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The viewer spec (viewer › Composition): one list of places, three lists of ids (`tabs`, `cards`, `toolbar`) that say
// which entries of their place show and in what order, overrides by part id. Plain data a host edits; the default is a
// fresh value (`DefaultStructViewerSpec`).

import type { ReadonlyState } from '@molstar/core/reactive';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import type { CanvasEffect, EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import type { PassRegistry, PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { IconRef } from '@molstar/ui/components/icon/icon';
import type { ParamEditor, ParamEditorKey } from '@molstar/ui/components/params/params-editors';
import type { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { ToolbarMenuRow } from '@molstar/ui/components/toolbar/toolbar';
import type { Child, ViewRenderer } from '@molstar/ui/dom';
import type { ShellViewContext } from '@molstar/ui/shell/shell-model';
import type { HoverPlacement } from '@molstar/ui/stage/stage-model';
import type { Ref, SceneNode, StructPlugin, TargetInput } from '@molstar/struct-plugin';
import type { PlaybackOptions } from './playback.js';
import { DefaultMenuForms } from './views/menu/forms.js';
import type { StructViewerLegendsSpec } from './views/looks/stage-looks.js';
import type { StructViewerMenuSpec } from './views/menu/menu-model.js';
import type { SelectionPanelOptions } from './views/selection/selection-model.js';
import type { StructViewer } from './viewer.js';
import { DefaultParts } from './views.js';

/** The UI's themes (F-THEME-1): `@molstar/ui`'s tokens, `auto` the system's light or dark. */
export type UiTheme = 'light' | 'dark' | 'blue' | 'contrast' | 'auto';
export const UiThemes: readonly UiTheme[] = ['auto', 'light', 'dark', 'blue', 'contrast'];

/** What a view of the viewer gets: the shell's context, the plugin, the viewer. */
export interface StructViewContext extends ShellViewContext {
  readonly plugin: StructPlugin;
  readonly viewer: StructViewer;
}

/**
 * An `export-output` part's context (viewer › Export, The shared frame): the frame's rows (Resolution, Axes, Scale,
 * Legend) as a form for the part to draw first in its own `FormGroup`, so they share its value column.
 */
export interface ExportOutputContext extends StructViewContext {
  readonly exportFrame?: ParamsFormModel;
}

interface PartBase {
  /** `<owner>.<kind>.<name>` (`core.tab.scene`): an override and the order lists reach it. */
  readonly id: string;
  readonly label: string;
  readonly icon: IconRef;
}

/** A panel on the rail (F-SHELL-4): `dock` its part of the rail (default `strip`). */
export interface RailTabPart extends PartBase {
  readonly place: 'rail-tab';
  readonly view: ViewRenderer<StructViewContext>;
  readonly dock?: 'head' | 'strip' | 'foot';
  /** In the compact tab bar (default true for `head` and `strip`). */
  readonly compactBar?: boolean;
  /** A conditional tab (EC-209): shown while this holds. */
  readonly when?: (viewer: StructViewer) => ReadonlyState<boolean>;
  readonly fill?: boolean;
  /** Its header when it differs from its label: a view (Home's wordmark). */
  readonly heading?: (viewer: StructViewer) => Child;
}

/**
 * A panel opened on demand (F-SHELL-6; viewer › Layout): docked in the panel as every side panel (the shell's
 * `onDemand`), hidden until opened, on the rail while open; its ✕ goes back to the panel it was opened over.
 */
export interface CardPart extends PartBase {
  readonly place: 'card';
  readonly view: ViewRenderer<StructViewContext>;
  /** @deprecated A docked panel stays on a press outside: ignored. */
  readonly persistent?: boolean;
  /** @deprecated A docked panel has the panel's width (the person resizes it): ignored. */
  readonly widthPx?: number;
  /** Its content takes the body's height and scrolls its own parts. */
  readonly fill?: boolean;
  /** Its header when it differs from its label: a view (the Story card's current step). */
  readonly heading?: (viewer: StructViewer) => Child;
}

/**
 * A plot beside the structure (F-SHELL-17): in the panel's place, or floating over the canvas. Its marks are
 * `highlight.mark`s owned by its id, cleared when it closes (EC-226).
 */
export interface StagePanePart extends PartBase {
  readonly place: 'stage-pane';
  readonly view: ViewRenderer<StructViewContext>;
  /** Available while this holds: closed when it turns false, `view.open` refused while false. None: always. */
  readonly when?: (viewer: StructViewer) => ReadonlyState<boolean>;
}

/**
 * A page (the state tree, F-TREE-1): the full main area, opaque, over the stage; off the rail, opened by its command.
 * Not made when the plugin lacks `command`.
 */
export interface PagePart extends PartBase {
  readonly place: 'page';
  readonly view: ViewRenderer<StructViewContext>;
  /** The command the page needs: absent from the plugin, the page is not made. */
  readonly command?: string;
}

/**
 * A band over the canvas (the sequences, F-SEQ-1): a pane of the split stage above it, resizable by its edge, never
 * over the structure; no header. Shown while `shown` holds.
 */
export interface StageTopPart extends PartBase {
  readonly place: 'stage-top';
  readonly view: ViewRenderer<StructViewContext>;
  shown(viewer: StructViewer): ReadonlyState<boolean>;
  /** Its height when first shown (px; default the shell's 96); then its last height, kept in the `layout` store. */
  readonly heightPx?: number;
  /**
   * The height its content wants (px; undefined until known): with it, the band shows at that height, at most
   * `maxShare` of the stage, until the person drags one (kept as `heightPx`'s), and follows it while shown.
   */
  contentHeight?(viewer: StructViewer): ReadonlyState<number | undefined>;
  /**
   * The most of the stage's height a band fitting its content takes (default the shell's 0.4; the shell's `band.maxShare`
   * is one for every band: the least the parts give): past it, it scrolls.
   */
  readonly maxShare?: number;
  /** Px from the band's top right to its fold and menu, lining them up with its content (ui shell §2.1, Bands). */
  readonly endInset?: { readonly x?: number; readonly y?: number };
}

/** A button of the canvas toolbar (F-CANVAS-1): its `group` a block of the pill, `where: 'more'` under More. */
export interface ToolbarPart extends PartBase {
  readonly place: 'canvas-toolbar';
  readonly group: string;
  readonly where?: 'pill' | 'more';
  run?(viewer: StructViewer, anchor: HTMLElement): void;
  menu?(viewer: StructViewer): readonly ToolbarMenuRow[] | ReadonlyState<readonly ToolbarMenuRow[]>;
  pressed?(viewer: StructViewer): ReadonlyState<boolean>;
  /**
   * The stage pane it toggles (the pane's id): pressed while the pane is open and on screen (a docked pane covered by
   * another panel of its group is open on the rail, not shown: the button is not pressed), a press shows the pane
   * (`command` when given, else `view.open`) or, shown, closes it. `run` and `pressed` override.
   */
  readonly pane?: string;
  /** Its words by state, for a row under More that says what it does now (Show controls, Hide controls), not a check. */
  labelOf?(viewer: StructViewer): ReadonlyState<string>;
  /** Shown while this holds (default: while its command is composed, `command`). */
  visible?(viewer: StructViewer): boolean | ReadonlyState<boolean>;
  /** Greyed while this holds, a string its reason (Fullscreen where the page does not allow it); followed as it changes. */
  disabled?(viewer: StructViewer): ReadonlyState<boolean | string>;
  badge?(viewer: StructViewer): ReadonlyState<IconRef | undefined>;
  /** The command it runs: absent from the plugin, the button is not shown. */
  readonly command?: string;
  /** Its key (`M`, `mod+E`): the view menu's key hint at the row's end (ui's `keyHint`), never in the label. */
  readonly shortcut?: string;
}

/**
 * A rail item that is no view (F-SHELL-4): `corner`, the rail's last button in the shell's bottom-right corner (the
 * command menu's, which MENU brings as `core.rail.commands`); else under the foot (the theme's place).
 */
export interface RailItemPart extends PartBase {
  readonly place: 'rail-item';
  readonly corner?: boolean;
  /** A short text under the icon (a key: `⌘K`). */
  readonly caption?: string;
  run?(viewer: StructViewer, anchor: Element): void;
  menu?(viewer: StructViewer): readonly ContextMenuItem[];
}

/** A corner of the stage a canvas overlay sits in. */
export type OverlayCorner = 'top-left' | 'top-right' | 'bottom-left' | 'bottom-right';

/**
 * A small overlay in a corner of the stage (viewer › Places, Canvas overlay): a legend, a scale bar; never over the
 * centre. Stacked with the corner's own chrome, after it; past `viewerSpec.overlay.maxPerCorner` (1 on a narrow stage)
 * behind the corner's "N more" button. Shown while `when` holds (always without one). Never in the image export.
 */
export interface CanvasOverlayPart {
  readonly place: 'canvas-overlay';
  readonly id: string;
  readonly label: string;
  readonly corner: OverlayCorner;
  readonly view: ViewRenderer<StructViewContext>;
  readonly when?: (viewer: StructViewer) => ReadonlyState<boolean>;
}

/** What a menu row is asked about: the atom menu's and the summary's target, a node menu's node. */
export interface MenuRowContext {
  readonly target?: TargetInput;
  readonly node?: SceneNode;
  /** The plugin the menu is over (set by the viewer): a `when` reads its models. */
  readonly plugin?: StructPlugin;
}

/**
 * A row of a menu (viewer › Places, Menu rows): the atom menu's (after the built-in rows), the selection summary's
 * (before More in Selection), a scene node's (after the built-in rows). Runs `command` with `args(on)` as the person's;
 * left out when its command is not composed, or when `when` is false; a `when` that throws leaves it out, said once
 * (`struct.place.when-threw`, a warning).
 */
export interface MenuRowPart {
  readonly place: 'atom-menu' | 'summary-menu' | 'node-menu';
  readonly id: string;
  readonly label: string;
  readonly icon?: IconRef;
  readonly command: string;
  args?(on: MenuRowContext): object;
  when?(on: MenuRowContext): boolean;
}

/**
 * A part of the scene tree's node rows (viewer › Places, Scene row part): an eye, a badge, a value, drawn before the
 * row's own eye on each node row `when(node)` holds for; its view gets the node. One whose view throws draws nothing.
 */
export interface SceneRowPart {
  readonly place: 'scene-row-part';
  readonly id: string;
  readonly label: string;
  when?(node: SceneNode): boolean;
  readonly view: ViewRenderer<StructViewContext & { readonly node: SceneNode }>;
}

/** What a Scene other row is asked about: the plugin and the structure whose Other group it is in. */
export interface SceneOtherRowOn {
  readonly plugin: StructPlugin;
  readonly structure: Ref;
}

/** What a Scene other row's body gets: the view's context, its structure, its debounced edits. */
export interface SceneOtherRowContext extends StructViewContext {
  readonly structure: Ref;
  /**
   * Runs `command` as the person's `ms` (300) after the last call (a slider's drag): a call pending when the body
   * unmounts (the row folds, unpicked, its structure gone) is cancelled (EC-224).
   */
  edit(command: string, args: object, ms?: number): void;
}

/**
 * A row of a structure's Other group in Scene (viewer › Places, Scene other row): the extension gives its content,
 * the viewer the row's chrome (eye, label, line, busy, Open; the inspector's fold and primary action). Shown while
 * `when(on)` holds (none: always); a state is followed, so outside state that changes asks again (EC-40, EC-222).
 */
export interface SceneOtherRowPart {
  readonly place: 'scene-other-row';
  readonly id: string;
  readonly label: string;
  readonly icon?: IconRef;
  when?(on: SceneOtherRowOn): boolean | ReadonlyState<boolean>;
  /**
   * Why the row has nothing for this structure, an answer found only by running (a service's, a refused read): the row
   * stays, muted, the reason ("RCSB PDB has no symmetry for this entry") its description after "Not available:", its
   * Open and eye disabled with it, the status line saying it once; its ⋯ › Hide dismisses it (ui tree spec §4). What can
   * be known cheaply stays in `when`: such a row is never offered.
   */
  unavailable?(on: SceneOtherRowOn): ReadonlyState<string | undefined>;
  /** The line after the label (its state now: "4 operators", "fetched"). */
  line?(on: SceneOtherRowOn): ReadonlyState<string>;
  /** An eye: whether it shows, and the command a press runs (`args(on, visible)`, default `{ structure, visible }`). */
  readonly eye?: {
    shown(on: SceneOtherRowOn): ReadonlyState<boolean>;
    readonly command: string;
    args?(on: SceneOtherRowOn, visible: boolean): object;
    /**
     * What a press that shows runs first (a fetch the show needs, `{ structure }` by default): the eye's command only
     * once it succeeded and `ready(on)` holds (an answer with nothing to show is the row's `unavailable`, said once).
     */
    readonly first?: { readonly command: string; ready?(on: SceneOtherRowOn): boolean };
  };
  /**
   * What the eye made, removed with its subtree, where hiding keeps it (a unit cell; a row whose eye-off removes needs
   * none): the row's ⋯ › Remove while `made(on)`, its command run with `args(on)` (default `{ structure }`). Why: the
   * author (2026-12-02), "add ... to the rows we make visible with the eye icon to be able to remove their subtrees".
   */
  readonly remove?: {
    readonly command: string;
    made(on: SceneOtherRowOn): ReadonlyState<boolean>;
    args?(on: SceneOtherRowOn): object;
  };
  /**
   * The view it has elsewhere (a stage pane, a card), by its open command, which may be async (fetch, then open): the
   * row's Open button, Enter or a double-click, and the inspector's primary action, `title` ("Open the PAE plot").
   */
  readonly opens?: {
    readonly command: string;
    readonly title: string;
    args?(on: SceneOtherRowOn): object;
    /** The primary action's label now, when it differs from `title` (before a fetch: "Fetch PAE (AlphaFold DB)"). */
    label?(on: SceneOtherRowOn): ReadonlyState<string>;
    /** Why it cannot run now (a read the policy refuses): Open and the primary action disabled, the reason their tip. */
    refused?(on: SceneOtherRowOn): ReadonlyState<string | undefined>;
  };
  /** The folded body: in the inspector while the row is picked and its fold open. */
  readonly view?: ViewRenderer<SceneOtherRowContext>;
  /**
   * A compact body under its row in the tree (one row high: a select, a line with a button), folded with the row (open
   * until the person folds it); mounted while the row is open and drawn, its pending edit cancelled as it unmounts.
   * The full body stays the inspector's (`view`).
   */
  readonly compact?: ViewRenderer<SceneOtherRowContext>;
}

/** A lazy viewer part's row, declared before its code loads (drawn as its label, a placeholder and Retry). */
export type SceneOtherRowStub = Pick<SceneOtherRowPart, 'place' | 'id' | 'label' | 'icon' | 'when'>;

/**
 * An extension's viewer part (viewer › Composition): its places, after the spec's own, owned by its id (the same id as
 * its plugin part, which the plugin must compose: EC-221).
 */
export interface StructViewerExtension {
  readonly id: string;
  readonly places: readonly PlaceContribution[];
}

/**
 * A lazy viewer part: its Scene other rows declared (`stub`), drawn as placeholders until its plugin part loads; then
 * `load` brings its rows (each over the stub of its id). Its other places are given whole in the stub, composed at
 * creation as an eager part's (their views the part's own chunks, the shell's `lazyView`: the start carries their ids, labels and
 * `when`s only).
 */
export interface LazyStructViewerExtension {
  readonly id: string;
  readonly stub: { readonly places: readonly (SceneOtherRowStub | Exclude<PlaceContribution, SceneOtherRowPart>)[] };
  load(): Promise<{ readonly id: string; readonly places: readonly SceneOtherRowPart[] }>;
}

/**
 * An editor (viewer › Places, Editor): a control for a param wherever a form draws it (the inspector, the state tree),
 * by its provider (`representation:<name>`, `color-theme:<name>`, `preset:<id>`, …), its field format or its type, in
 * the viewer's one registry (`viewer.editors`). One that throws leaves the row to its own control (EC-250), said once.
 */
export interface EditorPart {
  readonly place: 'editor';
  readonly id: string;
  readonly key: ParamEditorKey;
  readonly editor: ParamEditor;
}

/** The places whose parts are sections of a view (F-SHELL-16): the slot is the place's name. */
export type SectionPlace =
  | 'home-import'
  | 'selection-section'
  | 'settings-section'
  | 'export-section'
  /** A second output of the Export tab's Image section (an animation): its view, picked by the Image | … switch. */
  | 'export-output'
  | 'canvas-section'
  | 'inspector-section';

/** What a section's `when` is asked with: the plugin and the view's subject now (the inspector's: its scene node). */
export interface SectionOn {
  readonly plugin: StructPlugin;
  readonly subject: unknown;
}

export interface SectionPart {
  readonly place: SectionPlace;
  readonly id: string;
  readonly label: string;
  readonly view: ViewRenderer<StructViewContext>;
  readonly order?: number;
  readonly open?: boolean;
  /**
   * Shown while this holds (none: always): asked again as the view's subject changes; a state answer is followed, its
   * changes asking again (a fact computed off the frame). A state is followed while the viewer lives: give the same one
   * for the same thing (cached by it), never a new one each ask. One that throws leaves the section out, said once
   * (`struct.place.when-threw`).
   */
  when?(on: SectionOn): boolean | ReadonlyState<boolean>;
}

/** One contribution to the one list of places. */
export type PlaceContribution =
  | RailTabPart
  | CardPart
  | StagePanePart
  | PagePart
  | StageTopPart
  | ToolbarPart
  | RailItemPart
  | CanvasOverlayPart
  | MenuRowPart
  | EditorPart
  | SceneRowPart
  | SceneOtherRowPart
  | SectionPart;

/** Ids of a place's entries in order; `'...'` every entry not named, in the places' order (at most one). */
export type PlaceOrder = readonly string[];

export interface StructViewerLayoutSpec {
  /** `auto`: desktop, or compact below `compactBelowPx`; `embedded` the host's choice only (F-SHELL-10). */
  readonly mode?: 'auto' | 'desktop' | 'compact' | 'embedded';
  /** The rail tab open at start when nothing is loaded (`viewerSpec.home.atStart`); none: Home. */
  readonly start?: string;
  /** 720: the viewer's own width under which it is compact (F-SHELL-9). */
  readonly compactBelowPx?: number;
  /** 560: the stage's width under which the corner takes its own row and the toolbar folds. */
  readonly cornerRowBelowPx?: number;
}

/**
 * What the page's canvas draws (viewer › Ports › Canvas host): its effects (`Canvas3DOptions.effects`) and its
 * context's optional passes (`Canvas3DContext.Attribs.passes`); one left out is the built-in set (`DefaultCanvasEffects`,
 * `DefaultPasses`). Settings shows only the rows of what it draws (viewer › Looks › Canvas settings, What the canvas
 * draws).
 */
export interface StructViewerCanvasSpec {
  readonly effects?: EffectList | Iterable<CanvasEffect>;
  readonly passes?: PassRegistry | PassSet;
}

export interface StructViewerSpec {
  readonly layout?: StructViewerLayoutSpec;
  /** What the canvas draws: its effects and optional passes (the full sets in the default spec). */
  readonly canvas?: StructViewerCanvasSpec;
  /** The UI's theme until the person picks one (kept in the `layout` store); default `auto`. */
  readonly theme?: UiTheme;
  /**
   * The canvas's background follows the theme's light or dark unless the person set one (viewer › Themes): the
   * plugin's `look.behavior.background-follows-ui` turned on as the host's layer at creation, so the person's switch in
   * Settings still wins; default on.
   */
  readonly backgroundFollowsTheme?: boolean;
  /**
   * A status mark by the app's name ("Beta"): Home's heading and Help show it; none by default, the app sets it
   * (viewer › Composition).
   */
  readonly badge?: string;
  /** The glass empty mark (the only splash); default on. */
  readonly splash?: boolean;
  /** The one list of contributions: the built-ins' parts and extensions'. */
  readonly places: readonly PlaceContribution[];
  readonly tabs?: PlaceOrder;
  readonly cards?: PlaceOrder;
  readonly toolbar?: PlaceOrder;
  /** By part id: `null` removes it, an object patches its fields. */
  readonly overrides?: Readonly<Record<string, null | object>>;
  /** Extensions' viewer parts, their places after `places` (each needs its plugin part composed: EC-221). */
  readonly extensions?: readonly (StructViewerExtension | LazyStructViewerExtension)[];
  readonly playback?: PlaybackOptions;
  /** The command menu (viewer › Command menu): the group minimum, the placement, where commands live, own forms. */
  readonly menu?: StructViewerMenuSpec;
  /** The Selection panel (viewer › Selection): names in the summary, one section open, Superpose's reference. */
  readonly selection?: SelectionPanelOptions;
  /** How long every Restore stays (ms, 8,000): a cleared selection's in the bar, a removed snapshot's. */
  readonly restoreMs?: number;
  /** The descriptions' Markdown (viewer › Markdown): an image's height at most (px, 320; a click shows it whole). */
  readonly markdown?: { readonly maxImageHeight?: number };
  /** The legends of the themes in use over the canvas (viewer › Looks › Legends): shown (default: off, until `view.legends` or a Show legend), and how many. */
  readonly legends?: StructViewerLegendsSpec;
  /**
   * Where the hover label shows (viewer › Stage › Hover label): `bottom-right` (default, above the toolbar), `top-right`
   * (below the band), `cursor` (beside the pointer), `auto` (the bottom right, beside the pointer on a small stage).
   */
  readonly hoverLabel?: HoverLabelPlace;
  /** The Settings view (viewer › Settings): the behaviors listed first (default: the focus's surroundings). */
  readonly settings?: { readonly behaviorsFirst?: readonly string[] };
  /** The Export view (viewer › Export). */
  readonly export?: {
    /** Download with Auto-crop waits for the preview to settle this long (ms, 2,000), then crops from the render. */
    readonly frame?: { readonly maxWaitMs?: number };
  };
  /**
   * The busy overlay (viewer › Stage › Busy): shown only once what holds the app (a person's export) has run this long
   * (ms, 1,000); a shorter one never flashes it. The status line's task keeps `config.reporting.tasks.showAfterMs`.
   */
  readonly busy?: { readonly showAfterMs?: number };
  /**
   * The stage's bottom row (viewer › Stage › Status): the width kept clear at its middle (px, 160), so the status line
   * never runs under what the canvas draws there (the camera helper's scale line: 120 px at most and its label).
   */
  readonly bottomRow?: { readonly reservePx?: number };
  /** The canvas overlays (viewer › Places, Canvas overlay): how many a corner shows before its "N more" (2). */
  readonly overlay?: { readonly maxPerCorner?: number };
  /** The stage pane: in the panel's place (default) or floating, and the floating box (F-SHELL-17). */
  readonly stagePane?: {
    readonly open?: 'panel' | 'floating';
    readonly floating?: { readonly width: number; readonly height: number; readonly inset: number };
  };
}

/** Where the hover label shows (`StructViewerSpec.hoverLabel`). */
export type HoverLabelPlace = 'bottom-right' | 'top-right' | 'cursor' | 'auto';

/** The stage's placement for a hover label place (`@molstar/ui`'s names: its bottom right is `corner`). */
export function hoverPlacement(place: HoverLabelPlace | undefined): HoverPlacement {
  return place === undefined || place === 'bottom-right' ? 'corner' : place;
}

/** The stage pane's floating box by default: a square plot at the stage's top right, 12 px in (viewer › Layout). */
export const DefaultStagePaneBox = { width: 420, height: 480, inset: 12 } as const;

export const DefaultViewerLayout = { compactBelowPx: 720, cornerRowBelowPx: 560 } as const;

/** The default viewer (viewer › Composition): every built-in part, the rail, cards and pill in their order. */
export function DefaultStructViewerSpec(): StructViewerSpec {
  return {
    layout: { mode: 'auto', ...DefaultViewerLayout },
    canvas: { effects: DefaultCanvasEffects, passes: DefaultPasses },
    theme: 'auto',
    backgroundFollowsTheme: true,
    splash: true,
    places: DefaultParts(),
    tabs: [
      'core.tab.home',
      'core.tab.scene',
      'core.tab.selection',
      'core.tab.state-tree',
      'core.tab.snapshots',
      'core.tab.animation',
      'core.tab.export',
      '...',
      'core.tab.history',
      'core.tab.settings',
      'core.tab.help',
    ],
    cards: ['...'],
    toolbar: ['...'],
    playback: { place: 'auto' },
    menu: { groupMin: 3, placement: 'centred', forms: DefaultMenuForms() },
    selection: { summary: { namedStructures: 3 }, oneOpen: true, superposeReference: 'first' },
    restoreMs: 8000,
    markdown: { maxImageHeight: 320 },
    settings: { behaviorsFirst: ['focus.behavior.surroundings'] },
    legends: { show: false, max: 3 },
    hoverLabel: 'bottom-right',
    bottomRow: { reservePx: 160 },
    overlay: { maxPerCorner: 2 },
    stagePane: { open: 'panel', floating: { ...DefaultStagePaneBox } },
  };
}
