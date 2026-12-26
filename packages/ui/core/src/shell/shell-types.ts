/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ShellPart } from './shell-part.js';
import type { ReadonlyState } from '@molstar/core/reactive';
import type { Action, ActionSource } from '../components/action/action.js';
import type { MenuItem } from '../components/context-menu/context-menu.js';
import type { IconRef } from '../components/icon/icon.js';
import type { Child, MaybeReactive } from '../dom/index.js';
import type { ViewRenderer } from '../dom/view.js';
import type { AreaCorner, BandMode, DockTarget, Rect, ShellLayout, Side, ViewMoves, ViewRef } from './layout.js';
import type { ShellLabels } from './shell-labels.js';
import type { CardAt } from '../components/card/floating-card.js';
import type { ShellModel } from './shell-model.js';

/**
 * Where a view shows (shell §3; it may look different in each): `stage`, a pane of the main area's region; `band`,
 * along an edge of the content (shell §2.1).
 */
export type ViewPlacement = 'docked' | 'window' | 'card' | 'page' | 'modal' | 'sheet' | 'stage' | 'band';

/** What a view is rendered with. */
export interface ShellViewContext {
  readonly shell: ShellModel;
  /** The view's ref in the layout (its id, or `id#key` for an instance). */
  readonly ref: ViewRef;
  /** The instance's key (`instances: 'many'`). */
  readonly key?: string;
  /** What it is about (given to `show`): the item a plot is of, an item an inspector shows. */
  readonly subject: ReadonlyState<unknown>;
  /** The section to bring into view (`show(id, { section })`), anew at each such `show`. */
  readonly focus: ReadonlyState<string | undefined>;
  readonly placement: ViewPlacement;
  /** Closes it where it is (`ShellModel.close`: a layer's view leaves it; a placed view is hidden in its place). */
  close(): void;
  /** Its pane's port (shell §2.1): what the layout tells the pane, and the little the pane tells the layout. */
  readonly pane: PanePort;
}

/**
 * Where a view goes when it is first shown (shell §2): a docked group, a window, one of the shell's layers, or the main
 * area's region (`stage`: beside the app's content; `band`: a band at its first edge, `placements.edges`; shell §2.1).
 */
export type ViewHome = string | 'left' | 'right' | 'bottom' | 'float' | 'card' | 'page' | 'modal' | 'stage' | 'band';

/** A side of a node in the main area's region. */
export type StageSide = Side;

/**
 * Where a view is placed on the stage (shell §2.1, Placements): instead of the content, beside it, over it, along one of
 * its edges (a band), or not.
 */
export type StagePlacement = 'replace' | 'beside' | 'over' | 'band' | 'off';

/**
 * Where a view may be placed on the stage (shell §2.1, Placements): `sides`, where it may lie beside the content (the
 * first the default; none: every side); `edges`, where it may lie as a band (the first the default; default the top
 * and the bottom), `offEdge` why not at the others (the app's words; default `ShellLabels.notAtEdge`); `refuse`, a
 * placement it cannot take now, with the reason in the app's words (a state followed: a reason that comes and goes
 * greys a row and gives it back).
 */
export interface ViewPlacements {
  readonly sides?: readonly StageSide[];
  readonly edges?: readonly StageSide[];
  readonly offEdge?: MaybeReactive<string | undefined>;
  readonly refuse?: Partial<Record<StagePlacement, MaybeReactive<string | undefined>>>;
  /**
   * The placement a press of its item takes first (shell §2.1, A view's handle: its first placement; `pressTarget`),
   * then its others in the order beside, over, replace; default `beside`. Its last placement comes back after.
   */
  readonly first?: Exclude<StagePlacement, 'off'>;
  /**
   * What a drag of it onto the content's centre does (shell §3.10, Over and In place): `window` (default), a window at
   * the pointer; `stage`, In place and Over (each still refusable). A handle's menu and Move to are the same either way.
   */
  readonly drop?: 'window' | 'stage';
  /**
   * A docked home (shell §2.1, A view's handle): its tab (`ShellViewDef.home`, a docked group, at its `order`) is where
   * it lives; placed on the stage it leaves it (the group showing the next view), and `off` (or `place(ref, 'home')`)
   * returns it there, shown.
   */
  readonly home?: true;
  // How the view is drawn over or in place of the content (shell §2.1, An over view as a card)
  /**
   * Over the content as a card of its size (shell §2.1, An over view as a card), in the content's rectangle clear of the
   * stage's chrome (`ShellModel.contentInsets`). None: its frame covers the content's share and dims it. The view's,
   * never a `place` call's, so one view is never drawn two ways.
   */
  readonly card?: OverCard;
  /**
   * In place (`none`, default: its pane maximized; `chrome`: drawn in the content's share, the stage's
   * line, status row and bands kept over it, the content pane not maximized).
   */
  readonly replaceKeeps?: 'none' | 'chrome';
}

/**
 * A placed view's size along its side (shell §2.1, A placed view's size by side): px, or a share of the free rectangle
 * along that side (`'40%'`).
 */
export type RegionSize = number | `${number}%`;

/**
 * A placed view's size at `side` in px (shell §2.1, A placed view's size by side): the side's own where given, else the
 * one size; a share (`'40%'`) of `free` along that side (its width at the left or right, its height at the top or
 * bottom). Undefined when the view gives none (the caller's default).
 */
export function regionSizeOf(
  size: RegionSize | Partial<Record<StageSide, RegionSize>> | undefined,
  side: StageSide,
  free: { readonly width: number; readonly height: number },
): number | undefined {
  const s = typeof size === 'object' ? size[side] : size;
  if (typeof s === 'number') return s;
  if (typeof s !== 'string') return undefined;
  const share = Number.parseFloat(s);
  if (!Number.isFinite(share)) return undefined;
  return Math.round((share / 100) * (side === 'left' || side === 'right' ? free.width : free.height));
}

/** A grid's shape, columns × rows (`ShellModel.grid`; shell §2.1, A grid over the free rectangle). */
export type GridShape = '2x1' | '1x2' | '2x2';

/** An over view's card (`ViewPlacements.card`; shell §2.1). */
export interface OverCard {
  /** Its place (card §2): `center` (default) dims what lies under it, a corner leaves the rest live. */
  readonly at?: CardAt;
  /** px, or a share of that rectangle; never past it. Default 960 × 640 (`CardSize`). */
  readonly width?: RegionSize;
  readonly height?: RegionSize;
  /** Its header (title, menu, ✕), as a window's (default true). `false`: its name and close are the app's, on its line. */
  readonly header?: false;
}

/** An over view's card when it gives no size (shell §2.1). */
export const CardSize = Object.freeze({ width: 960, height: 640 });

/** The edges a band lies at when its view names none (`ViewPlacements.edges`; shell §2.1, Bands). */
export const DefaultBandEdges: readonly StageSide[] = ['top', 'bottom'];

/** A corner of the content (the folded bands' stack, `ShellOptions.band.foldTo`; shell §2.1, Bands). */
export type ContentCorner = 'top-left' | 'top-right' | 'bottom-left' | 'bottom-right';

/** How the app lays its bands (`ShellOptions.band`; shell §2.1, Bands). */
export interface BandOptions {
  /** The most of the main area a band takes across its edge (default `BandMaxShare`, 0.4); past it, it scrolls. */
  readonly maxShare?: number;
  /**
   * The corner the folded bands' buttons stack in (default `top-right`), before the app's own parts there; `app`: the
   * shell draws no stack, the app places `FoldedBands` (in its stage's top-right column, say).
   */
  readonly foldTo?: ContentCorner | 'app';
  // a cap per edge (shell §2.1, A cap per edge)
  /**
   * The most bands open at each edge (default none), a value or a state followed: opening one more there folds the one
   * opened first (the session's order of opening); a lower cap folds the oldest at once.
   */
  readonly maxOpen?: Partial<Record<Side, number>> | ReadonlyState<Partial<Record<Side, number>>>;
}

/**
 * A pane's status as the layout knows it (shell §2.1), for the pane's own content to react to (a stage shows its
 * toolbar while active or hovered): the layout gives the status, the panel decides what it shows.
 */
export interface PaneStatus {
  /** The pane a person or an agent works in (`activePane`): one at a time (the app's content when nothing was chosen). */
  readonly active: boolean;
  /** The pointer is over it. */
  readonly hovered: boolean;
  /** The focus is in it. */
  readonly focused: boolean;
  /** It is the one maximized pane. */
  readonly maximized: boolean;
  /** Several panes show (not one alone, nor one maximized): one on its own needs no mark of being the active one. */
  readonly several: boolean;
}

/**
 * What of a pane's bottom edge the shell's own chrome covers (px from each corner; shell §2.1): `ShellView`'s `over`
 * sits over the main area's bottom corners, so the pane in a corner keeps its own bottom bar clear of it.
 */
export interface PaneInsets {
  readonly bottomLeft: number;
  readonly bottomRight: number;
  /** What the main area's corner (Put back, the rail's toggle) covers of the content's top right (the content's only). */
  readonly topRight?: number;
  /** What the bands over the content cover of its edges (the content's pane only; shell §2.1, Bands). */
  readonly top?: number;
  readonly right?: number;
  readonly bottom?: number;
  readonly left?: number;
}

export const NoInsets: PaneInsets = { bottomLeft: 0, bottomRight: 0 };

/**
 * A pane's port (shell §2.1): the layout's side of a pane. The layout tells the pane where it stands (`status`, `insets`)
 * and does to it what a person does (maximize, float, close); the pane tells the layout only its title. What a pane
 * holds (a stage, a plugin) is the app's: the layout never stores it.
 */
export interface PanePort {
  /** The pane's id: `content` (the app's main view) or a view's ref (one kind of id in every pane API, shell §2.1). */
  readonly id: string;
  readonly status: ReadonlyState<PaneStatus>;
  readonly insets: ReadonlyState<PaneInsets>;
  /**
   * Its title (an instance's own: "Stage D"): tabs, a window's header, a frame's name; a state is followed in place (a
   * file's name, a summary). Returns the undo.
   */
  setTitle(title: string | ReadonlyState<string>): () => void;
  /**
   * Shows it alone in the main area, or every pane again (shell §2.1): a pane of the region alone, a window's out of its
   * window over the main area; nothing for a view that is no pane (docked beside the main area). The shell's chrome
   * stays (that is `toggleExpanded`, the shell's).
   */
  toggleMaximized(): void;
  float(): void;
  close(): void;
}

/** A view contributed by the app or an extension (shell §2: what a tab, a card, a dialog or a page is). */
export interface ShellViewDef {
  readonly id: string;
  /** Its name: the rail's tooltip, a tab's label, and its header unless `heading` says otherwise. */
  readonly title: string;
  /** Its header when it differs from its name: shorter text, or a view (a wordmark). */
  readonly heading?: string | (() => Child);
  readonly icon: IconRef;
  readonly render: ViewRenderer<ShellViewContext>;
  /**
   * What kind of thing the view shows now, when its title names the thing ("Style" under a title "Body"):
   * a muted word in its header after the title, before the actions; it goes before the title is cut
   * (styles §8.3).
   */
  readonly kind?: string | ReadonlyState<string>;
  /** What goes in its header after the title (a page's own tabs, a view's actions). */
  readonly actions?: ViewRenderer<ShellViewContext>;
  /**
   * Its place among the views of its group (across contributors), a number or a state followed: a change moves its tab
   * and rail button only (shell §2, Contributions by state).
   */
  readonly order?: number | ReadonlyState<number>;
  /** On a rail: its head (Home, a section of its own), the strip (default), or its foot (Settings, Help). */
  readonly place?: 'head' | 'strip' | 'foot';
  /** While false the view leaves its strip (it keeps its place and comes back there); a view that exists only sometimes. */
  readonly visible?: ReadonlyState<boolean>;
  /**
   * A count or a short mark on its tab, its rail button and its edge button (shell §2, badges); a number is read with its
   * title ("Issues, 3"); undefined, empty or 0 shows none.
   */
  readonly badge?: ReadonlyState<number | string | undefined>;
  /** Which rail buttons go under More first when the rail is too short: the higher, the sooner. */
  readonly priority?: number;
  /** In the compact layout's bar (the rest go under More there). */
  readonly compactBar?: boolean;
  /** Its size as a window (default `DefaultWindowSize`, 360 × 320). */
  readonly size?: { readonly width: number; readonly height: number };
  /** The least size of a window holding it (every window rectangle the shell sets, `MinWindow` at least). */
  readonly minSize?: { readonly width: number; readonly height: number };
  /**
   * Where it goes (default the right group): a docked group's id (`left`, `right`, `bottom`: the edge containers, made at
   * their side when not there; shell §2, homes), a window or a layer at `show`, the main area's region.
   */
  readonly home?: ViewHome;
  /**
   * Its place in the main area's region, for `home: 'stage'` (`side` of the app's content, default right; `size` px,
   * default `DefaultGroupSize`) and `home: 'band'` (`size`: its size before it measures its content; shell §2.1, Bands).
   */
  readonly region?: {
    readonly side?: StageSide;
    /** One size, or one a side (shell §2.1, A placed view's size by side): a side's where given, else the one, else 40 %. */
    readonly size?: RegionSize | Partial<Record<StageSide, RegionSize>>;
    /**
     * Its pane's length across its side (shell §2.1, A pane as long as its content): `whole` (default), the side's; or
     * `content`, its header and content's, at the side's start, the rest of the side the content's. Only for a pane
     * beside the content alone along its side (not split with another, not a grid's cell), not while maximized.
     */
    readonly across?: 'whole' | 'content';
  };
  /** Where it may be placed on the stage, and what it refuses with its reason (`ShellModel.place`, shell §2.1). */
  readonly placements?: ViewPlacements;
  /**
   * As a band (shell §2.1, Bands): `mode`, over the content (default) or pushing it, until the person picks; `end`, px
   * from the band's end (its right; a band at the left or right, its bottom) to its fold and menu past its inner edge, so
   * they line up with the view's own content (default 0).
   */
  readonly band?: {
    readonly mode?: BandMode;
    readonly end?: number;
    /** No padding around the view in its band: it draws from edge to edge and insets itself. */
    readonly bare?: boolean;
    // a band's header (shell §2.1, A band's header)
    /** A 28 px line at the band's top (default none: its little chrome): its name, words and controls, its edge's menu. */
    readonly header?: BandHeader;
  };
  /** `many`: the app opens instances by a key, each its own place and state (two plots side by side). */
  readonly instances?: 'single' | 'many';
  /** False: its geometry is not kept (it opens at its default place and size each time; shell §2, A place kept). */
  readonly remember?: boolean;
  /** A card that stays on a press outside it (Escape or its ✕ close it). */
  readonly persistent?: boolean;
  /**
   * A docked view opened on demand (shell §2, hidden views): a story, a plot, a form opened from another view. Placed
   * at its home hidden (at registration, restore and reset; a saved layout leaves it out), on its strip from its
   * `show` until it is closed (another view shown over it keeps it there: Settings never closes a plot); its ✕ hides it and its group goes back to the view it was opened over (none: the group folds).
   * It opens where it was left (shell §2, A place kept); a band leaves the layout as it closes, its kept size remembered.
   */
  readonly onDemand?: boolean;
  /**
   * A card's own width (px, shell §3.6): at least the right column's, at most half the shell (an export's preview).
   * Default the column's.
   */
  readonly cardWidth?: number;
  /** Its content takes the body's whole height and scrolls its own parts (the body does not scroll). */
  readonly fill?: boolean;
  /**
   * Whether the person may move it, and where (docking L1, `ViewMoves`): `true`, anywhere; an object opts in too, with
   * the places it may not take (`float`, `region`, `docked`: false), `join: false` (it stands alone: never shares a
   * group), `homes` (the edge containers it may be docked in). Unset: it moves only under `ShellOptions.moves: 'all'`.
   * The object holds for every move, the app's calls too.
   */
  readonly moves?: ViewMoves;
  /**
   * `false`: the person cannot remove it (docking L2): no ✕ on its header, no Remove from layout or Put back row, its
   * `close` by the person refused (`ShellLabels.cannotRemove`). The app's own `close` still hides it. Default: removable.
   */
  readonly removable?: false;
  /**
   * A canvas, not a panel (shell §2.1): alone in its pane (in the main area's region, or maximized out of a window) it
   * has no header (a lone canvas has no chrome above it; its menu is a right-click on its tab when it has one).
   */
  readonly canvas?: boolean;
}

/** A section contributed to a slot of a view (an Export view's `export` slot): extensions add sections, not views. */
export interface ShellSection {
  readonly id: string;
  readonly slot: string;
  readonly title: string;
  /** Its header's words when they follow what it offers. */
  readonly heading?: ReadonlyState<string>;
  readonly order?: number;
  /** Shown only while this holds: asked again when the view's subject changes, and when `whenChanged` changes. */
  readonly when?: (ctx: ShellViewContext) => boolean;
  /** Changes when `when` may answer otherwise for reasons the list cannot see (a value fetched for the subject). */
  readonly whenChanged?: ReadonlyState<unknown>;
  /** Open until folded, in a list whose sections start folded. */
  readonly open?: boolean;
  /**
   * How many rows it draws now. A `SectionList` with an `empty` line shows it when every section that shows says 0; a
   * section without `count` counts as drawing (shell §2, Sections that count).
   */
  readonly count?: ReadonlyState<number>;
  readonly render: ViewRenderer<ShellViewContext>;
}

/** Where a tool stands on the rail, and what else its button shows or opens. */
export interface RailPlace {
  readonly id: string;
  /** Items of one group sit together, a hairline between groups; items without one go at the foot. */
  readonly group?: string;
  /**
   * In the shell's bottom-right corner: the rail's last button, under its Hide button (the command menu; shell §3.2).
   * Its `group` is ignored; it stays when the rail runs short.
   */
  readonly corner?: boolean;
  readonly order?: number;
  readonly priority?: number;
  /** A small caption under its icon, in place of the action's key. */
  readonly caption?: string;
  readonly visible?: ReadonlyState<boolean>;
  /**
   * Its menu, read as it opens: beside the button, on a press of an item whose action runs nothing (not on hover: the
   * pointer travels along the rail, and the hover is the tooltip's).
   */
  menu?(): readonly MenuItem[];
}

/**
 * A button on the rail that is no view, an app-wide tool (the theme, the command menu): an action (action §1) and its
 * place, its key drawn under the icon.
 */
export type RailItem = Action & RailPlace;

/** A view open in one of the shell's layers (a card, a page, a modal). */
export interface OpenLayer {
  readonly ref: ViewRef;
  readonly def: ShellViewDef;
  /** Where it was opened from (focus goes back there). */
  readonly anchor?: Element;
  /** The card it was opened from (shell §3.6): its Back returns there. Cards only. */
  readonly back?: OpenLayer;
}

export type ShellMode = 'desktop' | 'compact' | 'embedded';

/** An arrangement of the shell the app offers by name (`ShellOptions.layouts`): its words are the app's. */
export interface NamedLayout {
  readonly id: string;
  readonly label: string;
  readonly layout: ShellLayout;
}

/** What the app says of the corners new windows take (`ShellOptions.windowCorners`). */
export interface WindowCorners {
  /** What lies over the main area now: a corner by name, or rectangles relative to the area. */
  readonly occupied: () => readonly (Rect | AreaCorner)[];
  /** Px a window keeps from the edges (default 16). */
  readonly inset?: number;
}

export interface ShellOptions {
  /**
   * What the shell has beyond its docked views and the main area (shell §2.2): `standardParts()`, some of them (`windows()`,
   * `rail()` …), an app's own. Default none.
   */
  readonly parts?: readonly ShellPart[];
  /** Reads the rail's items that name a command (action §2): the app's command manager. */
  readonly source?: ActionSource;
  /** `auto` (default): compact below `compactWidth` of the shell's own width, desktop above. */
  readonly mode?: 'auto' | ShellMode;
  readonly compactWidth?: number;
  /** The layout to start from (a stored one: `validateLayout` is applied); default: the right group. */
  readonly layout?: unknown;
  /**
   * The arrangements the app offers by name (shell §2, Persistence; `ShellModel.applyLayout`). The first is the default:
   * what the shell starts from without `layout`, and what a reset returns to. Without them, the shell's own default.
   */
  readonly layouts?: readonly NamedLayout[];
  /**
   * Where a new window with no kept place opens (shell §2, Window geometry): at the first free corner of the free rectangle
   * (`freeCorner`: top right, top left, bottom left, bottom right), what `occupied` returns (rectangles relative to the
   * main area) taking a corner. Without it, the cascade.
   */
  readonly windowCorners?: WindowCorners;
  /**
   * An edge container's size when it is made (px; shell §2, homes): the left and the right column's width (default
   * `DefaultColumnSize`, 340), the bottom group's height (default `DefaultBottomSize`, 180).
   */
  readonly sizes?: { readonly left?: number; readonly right?: number; readonly bottom?: number };
  /** How bands lie (shell §2.1, Bands): their most share of the main area, the corner their folded buttons stack in. */
  readonly band?: BandOptions;
  /** The shell's words (shell §6): the app's replace the defaults (`DefaultShellLabels`, English) by name. */
  readonly labels?: Partial<ShellLabels>;
  /**
   * Which views the person may move (docking L1): `chosen` (default), those that opt in (`ShellViewDef.moves`); `all`,
   * every view. The app's own calls move any view (within its `moves`).
   */
  readonly moves?: 'chosen' | 'all';
  /** The layout fixed for the person from the start (`ShellModel.locked`): no layout rows, no drag. */
  readonly locked?: boolean;
  /** How many of the person's layout steps `undoLayout` keeps (docking L2; default 20, 0 none). */
  readonly layoutUndoDepth?: number;
  /**
   * Where the folded bottom group's one button is (shell §3.3): `rail` (default: in the rail's foot, nothing over the
   * main area; the handle when there is no rail) or `handle` (a small tab at the main area's bottom edge).
   */
  readonly bottomFold?: 'rail' | 'handle';
  /** A view dragged and dropped outside every target (shell §3.10): `float` (default), a window there; `cancel`. */
  readonly dropOutside?: 'float' | 'cancel';
  /**
   * Where the main area ends (shell §2.1, Docking): `beside` (default), where the docked parts begin; `over`, the
   * shell's box, the docked parts over its margins (a scene keeps its size as parts open). `ShellModel.free` says
   * which part of it no part covers.
   */
  readonly docking?: Docking;
  /**
   * A press on the main area that its content does not take moves the focus to its focusable group (shell §2.1).
   * Default: on in `over`, off in `beside`.
   */
  readonly focusOnPress?: boolean;
}

/** Where the main area ends (`ShellOptions.docking`, shell §2.1). */
export type Docking = 'beside' | 'over';

/** A distance from each edge of a rectangle (px): what the docked parts cover of the main area (`ShellModel.freeInsets`). */
export interface Insets {
  readonly top: number;
  readonly right: number;
  readonly bottom: number;
  readonly left: number;
}

/**
 * Who does a layout operation (docking L1, Whose moves the locks govern; L2, Undo), said by its caller: `person`, a
 * control's, a drag's or a command's the person runs: under the lock and the chosen views, and one undo step; the app's
 * (the default, `by` left out): only a view's `moves`, and no step.
 */
export interface ActOptions {
  readonly by?: 'person' | 'app';
  /**
   * `app`: the person's act through a control of the app's own (a plot opened by its button), said as theirs
   * (`LayoutChange.by`) under the app's rules: no lock, no chosen views, no undo step.
   */
  readonly under?: 'app';
}

/** Whose rules an operation is under: the person's only where it is theirs and not under the app's (`ActOptions`). */
export const ruledByPerson = (options: ActOptions | undefined) => options?.by === 'person' && options.under !== 'app';

/**
 * Who changed the layout (shell §2, Who did it): the person, the app, a hold of that name (as it begins and as it lets
 * go), a stored layout restored, or the shell itself fitting what shows (its width or the main area's size changed, a
 * view that shows on a condition came or went).
 */
export type LayoutBy = 'person' | 'app' | 'restore' | 'fit' | `hold:${string}`;

/**
 * A change of the layout as told to `ShellModel.onChange`: one an act, whatever the act wrote on its way. `previous` is
 * `layout` itself when only what is kept changed (`ShellModel.unheld`: a view closed that a hold hides).
 */
export interface LayoutChange {
  readonly layout: ShellLayout;
  readonly previous: ShellLayout;
  readonly by: LayoutBy;
}

/** How long a hold lasts beside its own `release` (`ShellModel.hold`): it is released when its owner is gone. */
export interface HoldOptions {
  /** A view the hold belongs to: closed, hidden, not there any more, the hold is released. */
  readonly owner?: ViewRef;
  /** Aborted, the hold is released (an extension that unloads). */
  readonly signal?: AbortSignal;
}

/** A change of the layout for a while (`ShellModel.hold`; shell §2, Holds). */
export interface LayoutHold {
  readonly name: string;
  /** Whether it still lasts (not released, not replaced by another of its name, its owner there). */
  readonly active: boolean;
  /** Gives back what it changed, but what someone else changed since; again, nothing. */
  release(): void;
}

/** Options of `show` (`by: 'person'`: a put back, an undo step; a target under the person's rules). */
export interface ShowOptions extends ActOptions {
  /** The instance (`instances: 'many'`). */
  readonly key?: string;
  readonly subject?: unknown;
  /** The section to bring into view. */
  readonly section?: string;
  /** What opened it: a card or a page gives focus back there; a new window opens beside it (`anchorRect`). */
  readonly anchor?: Element;
  /** The anchor's rectangle relative to the main area (where a new window opens). */
  readonly anchorRect?: Rect;
  /** Where it goes, for this once (a window instead of its home). */
  readonly target?: DockTarget;
}

/** The main area's size while it is not measured (headless, before the first layout): where new windows are placed. */
export const UnmeasuredArea = { width: 1200, height: 800 } as const;

/** A view's ref: its id, or `id#key`. */
export function viewRef(id: string, key?: string): ViewRef {
  return key === undefined ? id : `${id}#${key}`;
}

/**
 * The view id of a ref. An instance's (`id#key`) is sliced once and kept, so the readers on every layout write (the
 * band cap, a group giving way) allocate nothing; the kept ids are few (the refs a session opens), and dropped all at
 * once past `KeptIds`.
 */
export function viewIdOf(ref: ViewRef): string {
  const i = ref.indexOf('#');
  if (i < 0) return ref;
  let id = InstanceIds.get(ref);
  if (id === undefined) {
    if (InstanceIds.size >= KeptIds) InstanceIds.clear();
    id = ref.slice(0, i);
    InstanceIds.set(ref, id);
  }
  return id;
}

const KeptIds = 512;
const InstanceIds = new Map<ViewRef, string>();

/** The instance key of a ref (`id#key`), if it has one. */
export function keyOf(ref: ViewRef): string | undefined {
  const i = ref.indexOf('#');
  return i < 0 ? undefined : ref.slice(i + 1);
}

export const isLayerHome = (home: ViewHome | undefined) => home === 'card' || home === 'page' || home === 'modal';
/** A home that places a view when it is shown, not when it is registered: a window, the main area's region, a band. */
export const isShownHome = (home: ViewHome | undefined) => home === 'float' || home === 'stage' || home === 'band';
/** A home that is a docked group's tabs (a group's id, an edge's): not a window, a layer or the main area. */
export const isDockedHome = (home: ViewHome | undefined) => !isLayerHome(home) && !isShownHome(home);

// ---------------------------------------------------------------------------------------------------------------------
// A band's header (shell §2.1, A band's header)

/**
 * A band's header line (`ShellViewDef.band.header`): the view's icon and name, then `subtitle` (its words now: what it
 * shows, a count), then `controls()` (the view's own, made once with the band), then the edge's bands as one menu, its
 * fold and its close.
 */
export interface BandHeader {
  readonly subtitle?: MaybeReactive<string | undefined>;
  controls?(): Child;
}
