/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the layout's readers ask of it (shell §2): the index kept by a layout value, and the lookups on it. Split from `layout.ts`, which re-exports it all.

import {
  type BandNode,
  type GroupNode,
  type LayoutNode,
  type MainNode,
  type ShellLayout,
  type SplitNode,
  type ViewRef,
  type WindowNode,
} from './layout-types.js';
import { containsLeaf, stacked0 } from './layout-tree.js';

// ---------------------------------------------------------------------------------------------------------------------
// Reading

/**
 * What the layout's readers ask of it, looked up once per layout value (`layoutIndex`, kept by the value: a layout is
 * immutable, so every reader of one value, the model's derived states and the view's trees, shares one index). Why: a
 * drag writes a layout a frame, and each tree, group, splitter and port asked again by walking it (O(n²) a frame).
 */
export interface LayoutIndex {
  /** The main area's node (the first in the tree; a bare one when it has none). */
  readonly main: MainNode;
  /** Every group in the tree, in document order (`dockedGroups`). */
  readonly docked: readonly GroupNode[];
  /** Every node of the tree (the main area's region and its top group included) by id; the first of an id wins. */
  readonly nodes: ReadonlyMap<string, LayoutNode>;
  /** Each node's parent split (or the main area, for its region's root and its top group). */
  readonly parents: ReadonlyMap<string, LayoutNode>;
  /** Where each view is (docked first, then the windows). */
  readonly views: ReadonlyMap<ViewRef, ViewPlace>;
  /** Each group by id (docked first, then the windows). */
  readonly groups: ReadonlyMap<string, ViewPlace>;
  readonly rail: GroupNode | undefined;
  readonly rightColumn: LayoutNode | undefined;
  /** The groups of the right column. */
  readonly rightGroups: ReadonlySet<string>;
  /** The groups of the main area's region and its top group. */
  readonly regionGroups: ReadonlySet<string>;
  /** Every node of the main area's region (panes and splits). */
  readonly regionNodes: ReadonlySet<string>;
  /** The column split each group is a direct child of. */
  readonly columns: ReadonlyMap<string, SplitNode>;
  /** The cells at the same place in the other lines of their grid (`gridPeers`), for the cells of a grid only. */
  readonly gridPeers: ReadonlyMap<string, readonly string[]>;
}

const indexes = new WeakMap<ShellLayout, LayoutIndex>();

/** The layout's index (`LayoutIndex`), built at the first ask of a layout value and kept with it. */
export function layoutIndex(layout: ShellLayout): LayoutIndex {
  let ix = indexes.get(layout);
  if (!ix) indexes.set(layout, (ix = buildIndex(layout)));
  return ix;
}

function buildIndex(layout: ShellLayout): LayoutIndex {
  const docked: GroupNode[] = [];
  const nodes = new Map<string, LayoutNode>();
  const parents = new Map<string, LayoutNode>();
  const columns = new Map<string, SplitNode>();
  const peers = new Map<string, string[]>();
  let main: MainNode | undefined;
  const walk = (n: LayoutNode, parent: LayoutNode | undefined, nested: boolean) => {
    if (!nodes.has(n.id)) {
      nodes.set(n.id, n);
      if (parent) parents.set(n.id, parent);
    }
    if (n.kind === 'group') docked.push(n);
    else if (n.kind === 'split') {
      if (n.grid) gridLines(n, peers);
      for (const c of n.children) {
        if (n.dir === 'column' && c.kind === 'group') columns.set(c.id, n);
        walk(c, n, nested);
      }
    } else if (n.kind === 'main') {
      if (!main && !nested) main = n;
      // The main area's region, then its top overlay (shell §2.1).
      if (n.root) walk(n.root, n, true);
      if (n.top) walk(n.top, n, true);
      // and its bands (shell §2.1, Bands), in their order
      if (n.bands) for (const b of n.bands) walk(b, n, true);
    }
  };
  walk(layout.root, undefined, false);
  const groups = new Map<string, ViewPlace>();
  const views = new Map<ViewRef, ViewPlace>();
  const add = (place: ViewPlace) => {
    if (!groups.has(place.group.id)) groups.set(place.group.id, place);
    for (const v of place.group.views) if (!views.has(v)) views.set(v, place);
  };
  for (const g of docked) add({ group: g });
  for (const w of layout.windows) add({ group: w.group, window: w });
  const m = main ?? { kind: 'main', id: 'main' };
  const regionNodes = new Set<string>();
  const regionGroups = new Set<string>();
  const inRegion = (n: LayoutNode) => {
    regionNodes.add(n.id);
    if (n.kind === 'group') regionGroups.add(n.id);
    else if (n.kind === 'split') for (const c of n.children) inRegion(c);
  };
  if (m.root) inRegion(m.root);
  if (m.top) regionGroups.add(m.top.id);
  if (m.bands) for (const b of m.bands) regionGroups.add(b.id);
  const column = findRightColumn(layout);
  const rightGroups = new Set<string>();
  const inColumn = (n: LayoutNode) => {
    if (n.kind === 'group') rightGroups.add(n.id);
    else if (n.kind === 'split') for (const c of n.children) inColumn(c);
  };
  if (column) inColumn(column);
  return {
    main: m,
    docked,
    nodes,
    parents,
    views,
    groups,
    rail: findRailGroup(layout),
    rightColumn: column,
    rightGroups,
    regionGroups,
    regionNodes,
    columns,
    gridPeers: peers,
  };
}

/** Each cell of a grid's lines: the cells at its place in the other lines (`LayoutIndex.gridPeers`). */
function gridLines(grid: SplitNode, peers: Map<string, string[]>): void {
  for (const line of grid.children) {
    if (line.kind !== 'split') continue;
    for (let i = 0; i < line.children.length; i++) {
      const list: string[] = [];
      for (const other of grid.children) {
        if (other !== line && other.kind === 'split' && other.children[i]) list.push(other.children[i].id);
      }
      peers.set(line.children[i].id, list);
    }
  }
}

/** Where a view is: its group, and whether that group is a window's. */
export interface ViewPlace {
  readonly group: GroupNode;
  readonly window?: WindowNode;
}

/** Every group in the tree, in document order (left to right, top to bottom). */
export function dockedGroups(layout: ShellLayout): readonly GroupNode[] {
  return layoutIndex(layout).docked;
}

/** The main area's node. */
export function mainNode(layout: ShellLayout): MainNode {
  return layoutIndex(layout).main;
}

/** A node of the tree by id (the main area's region and its top group included). */
export function nodeOf(layout: ShellLayout, id: string): LayoutNode | undefined {
  return layoutIndex(layout).nodes.get(id);
}

/** Whether a node of any kind (a pane, a split) is in the main area's region. */
export function regionHas(layout: ShellLayout, id: string): boolean {
  return layoutIndex(layout).regionNodes.has(id);
}

/** Whether a docked group is in the main area's region (beside the app's content, shell §2.1) or its top overlay. */
export function inRegion(layout: ShellLayout, groupId: string): boolean {
  return layoutIndex(layout).regionGroups.has(groupId);
}

/** Every group, docked then windows (in stacking order). */
export function allGroups(layout: ShellLayout): GroupNode[] {
  return [...dockedGroups(layout), ...stacked(layout).map((w) => w.group)];
}

/** The windows bottom to top. */
export function stacked(layout: ShellLayout): WindowNode[] {
  return stacked0(layout.windows);
}

export function findView(layout: ShellLayout, ref: ViewRef): ViewPlace | undefined {
  return layoutIndex(layout).views.get(ref);
}

export function findGroup(layout: ShellLayout, id: string): ViewPlace | undefined {
  return layoutIndex(layout).groups.get(id);
}

/** Whether a group is a band (shell §2.1, Bands): a group of one view along an edge of the content. */
export function isBand(g: GroupNode | undefined): g is BandNode {
  return !!g && 'edge' in g;
}

/** The band `ref` lies in (shown or hidden there), if it lies in one. */
export function bandOf(layout: ShellLayout, ref: ViewRef): BandNode | undefined {
  const g = findView(layout, ref)?.group;
  return isBand(g) ? g : undefined;
}

const NoBands: readonly BandNode[] = [];

/** The bands of the main area, in their stacking order (shell §2.1, Bands). */
export function bandsOf(layout: ShellLayout): readonly BandNode[] {
  return mainNode(layout).bands ?? NoBands;
}

/** Every view in the layout (docked and in windows). */
export function placedViews(layout: ShellLayout): ViewRef[] {
  return allGroups(layout).flatMap((g) => g.views);
}

/**
 * The group whose strip is the rail (shell §2): the top group of the docked column at the shell's right edge (the last
 * child of the root row, or the root's right column). Undefined when no group is docked at the right edge.
 */
export function railGroup(layout: ShellLayout): GroupNode | undefined {
  return layoutIndex(layout).rail;
}

function findRailGroup(layout: ShellLayout): GroupNode | undefined {
  let n: LayoutNode = layout.root;
  for (;;) {
    if (n.kind === 'group') return n;
    if (n.kind === 'main' || n.kind === 'content') return undefined;
    const last: LayoutNode = n.dir === 'row' ? n.children[n.children.length - 1] : n.children[0];
    if (!last || containsMain(last)) return undefined;
    n = last;
  }
}

/** The docked column at the shell's right edge (the rail's group, or the column split it is the top of). */
export function rightColumn(layout: ShellLayout): LayoutNode | undefined {
  return layoutIndex(layout).rightColumn;
}

function findRightColumn(layout: ShellLayout): LayoutNode | undefined {
  const root = layout.root;
  if (root.kind !== 'split' || root.dir !== 'row') return undefined;
  const last = root.children[root.children.length - 1];
  return last && !containsMain(last) ? last : undefined;
}

export function containsMain(n: LayoutNode): boolean {
  return containsLeaf(n, 'main');
}
