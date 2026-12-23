/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell layout's value and its constants (shell §2): the nodes, the windows, the sizes. Split from `layout.ts`, which re-exports it all.

/** A view in the layout: its id, or `id#key` for one instance of a view that has several (shell §2). */
export type ViewRef = string;

/** The layout value's version (shell §2, persistence): a stored value of another version is refused. */
export const LayoutVersion = 2;

/**
 * A group folded (shell §2, Folds): by the person (it unfolds on their explicit act or a `reveal`), by its part (the
 * app's rest: it had nothing to show; it unfolds when its content comes back, and at every explicit act), or by the
 * shell (the crowded rule's, for the main area's room: unfolded by the rule once there is room, never saved). A side
 * column's head folded by the person or the shell folds the column; rested by its part, it folds alone.
 */
export interface GroupFold {
  readonly by: 'person' | 'part' | 'shell';
}

/** A group: views shown one at a time, a strip to switch them. */
export interface GroupNode {
  readonly kind: 'group';
  readonly id: string;
  readonly views: readonly ViewRef[];
  /** The view it shows; undefined only when it has none to show. */
  readonly active?: ViewRef;
  /** Folded: only its strip shows (a rail's panel closed, a tab row's content folded), and who folded it. */
  readonly fold?: GroupFold;
  /** Its size along its parent split, px; undefined: it takes the rest. */
  readonly size?: number;
  /**
   * A pane's length across its side the person keeps (px; shell §2.1, A pane as long as its content), for a view whose
   * pane fits its content; undefined: it fits.
   */
  readonly across?: number;
}

/** How a band lies on the content (shell §2.1, Bands): over it (the content keeps its size), or pushing it (a pane). */
export type BandMode = 'over' | 'push';

/**
 * A band (shell §2.1, Bands): a group of one view laid along an edge of the content. Its `size` is the size the person
 * keeps (px across its edge); none: it fits its content. `mode` is the person's choice (none: the view's); `folded`, it
 * takes no room and waits in a corner stack.
 */
export interface BandNode extends GroupNode {
  readonly edge: Side;
  readonly mode?: BandMode;
  readonly folded?: true;
}

/**
 * The app's main area: exactly one in a layout, in the tree. Its region (shell §2.1): `root`, a tree of groups and
 * splits around the one `content` leaf (none: the content alone); `bands`, the views laid along the content's edges, in
 * their stacking order (at one edge, the first nearest the edge).
 */
export interface MainNode {
  readonly kind: 'main';
  readonly id: 'main';
  readonly root?: LayoutNode;
  readonly bands?: readonly BandNode[];
}

/** The app's own main view in its region: exactly one there when the region has a tree; it takes the rest. */
export interface ContentNode {
  readonly kind: 'content';
  readonly id: 'content';
}

export interface SplitNode {
  readonly kind: 'split';
  readonly id: string;
  /** `row`: children side by side; `column`: stacked. */
  readonly dir: 'row' | 'column';
  readonly children: readonly LayoutNode[];
  readonly size?: number;
  /**
   * A grid (shell §2.1): its children are splits of the other direction with as many children each, lined up: resizing
   * a cell resizes the cells of its row (or column) in every child, so a line across the grid moves as one. Kept only
   * while the shape holds (a pane split again, one closed: no grid).
   */
  readonly grid?: true;
}

export type LayoutNode = GroupNode | MainNode | SplitNode | ContentNode;

export interface Rect {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

/** A floating window: a group with its rectangle (relative to the main area) and its place in the stack. */
export interface WindowNode {
  readonly group: GroupNode;
  readonly rect: Rect;
  /** Higher is on top. */
  readonly z: number;
}

export interface ShellLayout {
  readonly version: typeof LayoutVersion;
  readonly root: LayoutNode;
  readonly windows: readonly WindowNode[];
  /** Views out of view by the person's choice (`hide`); they keep their place. */
  readonly hidden: readonly ViewRef[];
  /** Whether the rail (and the docked column with it) shows. */
  readonly rail: boolean;
  /** The next id for a split or a group the layout makes. */
  readonly seq: number;
  /** Where views were left (shell §2, A place kept). A view that does not `remember` has none. */
  readonly places?: Readonly<Record<ViewRef, KeptPlace>>;
}

/** Where a view was left (`ShellLayout.places`): what it opens at again. */
export interface KeptPlace {
  /** In a window, or docked; none: it was in neither by choice. */
  readonly floating?: boolean;
  /** Its last window's rectangle, relative to the main area. */
  readonly rect?: Rect;
  /** The size kept of the band it left (px across its edge); none: it fitted its content. */
  readonly size?: number;
  /** The edge that band lay at, its mode, its place among the bands there (those left there counted). */
  readonly edge?: Side;
  readonly mode?: BandMode;
  readonly at?: number;
}

/** The right group's id: the default home of a view. */
export const RightGroup = 'right';

/** Smallest width a docked group or column takes (px); a height's least is `MinPaneSize`. */
export const MinGroupSize = 180;

/**
 * Smallest size a pane of the main area's region takes (px, shell §2.1): a strip docked above the content is a few rows,
 * not a panel.
 */
export const MinPaneSize = 64;

/** A pane's least kept length across its side (shell §2.1, A pane as long as its content): a header and a row (px). */
export const MinAcrossSize = 56;

/** The least width the main area keeps when docked sizes grow (px). */
export const MinMainSize = 240;

/** The rail's width (px; `--msui-shell-rail`). */
export const RailWidth = 40;

/** A docked group's size when nothing gave it one (px). */
export const DefaultGroupSize = 280;

/** A column's width at the left or the right edge when it is made (px; `ShellOptions.sizes`), and the card's without a column. */
export const DefaultColumnSize = 340;

/** The bottom group's height when it is made (px; `ShellOptions.sizes.bottom`, shell §2). */
export const DefaultBottomSize = 180;

/**
 * An edge container of the docked tree (docking L1, One tree; shell §2): a column at the shell's left or right edge (the
 * right one the rail's), a group under the main area between the columns.
 */
export type Home = 'left' | 'right' | 'bottom';

/** A side of a node. */
export type Side = 'left' | 'right' | 'top' | 'bottom';

/**
 * Where a move puts a view (docking L2; shell §2): every way a view changes place builds one. `size` is the px of the
 * group a move makes (default the level's: `DefaultGroupSize`, an edge's `ShellOptions.sizes`).
 */
export type DockTarget =
  /** Into a group's tabs, at `index` of its views (default the end). */
  | { readonly kind: 'tab'; readonly group: string; readonly index?: number }
  /** A new group beside a node (a group, the main area, the app's content, a split), on `side`. */
  | { readonly kind: 'split'; readonly node: string; readonly side: Side; readonly size?: number }
  /** Into an edge container (`withEdge`): a new group in it at `index`, the bottom group joined. */
  | { readonly kind: 'edge'; readonly home: Home; readonly index?: number; readonly size?: number }
  /** Beside the main area's content (shell §2.1), on `side`. */
  | { readonly kind: 'region'; readonly side: Side; readonly size?: number }
  /** A window at `rect` (relative to the main area). */
  | { readonly kind: 'float'; readonly rect: Rect }
  /** A band along `edge` of the content (shell §2.1, Bands), last in that edge's stack; `size` the size it keeps. */
  | {
      readonly kind: 'band';
      readonly edge: Side;
      readonly size?: number;
      readonly mode?: BandMode;
      /** Its place among the bands there (default the last). */
      readonly index?: number;
    };

/** A group split below another (Split below, px). */
export const DefaultSplitSize = 240;

/** The least size a band keeps across its edge (px: one line; shell §2.1, Bands). */
export const MinBandSize = 24;

/** The most of the main area a band takes across its edge (`ShellOptions.band.maxShare`; shell §2.1, Bands). */
export const BandMaxShare = 0.4;

/** A band's size before its content is measured, when its view gives none (`region.size`; px). */
export const DefaultBandSize = 96;

/** A window's size when its view gives none (px). */
export const DefaultWindowSize = { width: 360, height: 320 } as const;

/** Smallest size a window takes (px). */
export const MinWindow = { width: 240, height: 160 } as const;

/** The default layout: the main area alone (the right group is made as the first view is placed in it). */
export function defaultLayout(): ShellLayout {
  return { version: LayoutVersion, root: { kind: 'main', id: 'main' }, windows: [], hidden: [], rail: true, seq: 1 };
}
