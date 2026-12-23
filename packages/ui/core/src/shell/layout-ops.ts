/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The operations on a layout (shell §2, §2.1): each returns a new layout that keeps the invariants. Split from `layout.ts`, which re-exports it all.

import {
  type BandNode,
  DefaultBottomSize,
  DefaultColumnSize,
  DefaultGroupSize,
  type GroupFold,
  type DockTarget,
  type GroupNode,
  type Home,
  type LayoutNode,
  MinAcrossSize,
  MinBandSize,
  MinGroupSize,
  MinPaneSize,
  type Rect,
  type ShellLayout,
  type Side,
  type SplitNode,
  type ViewRef,
  type WindowNode,
} from './layout-types.js';
import { clean, normalize, withoutSize } from './layout-normalize.js';
import { findGroup, findView, layoutIndex, mainNode, placedViews, regionHas } from './layout-index.js';
import { bottomGroup, homeOf, splitsOutside, withEdge } from './layout-edges.js';

// ---------------------------------------------------------------------------------------------------------------------
// Operations

/**
 * Maps every node of the tree (bottom up); `fn` returns the node or undefined to remove it. A split whose children all
 * come back as they were is handed to `fn` as it is (the same object): an operation that changes one node rebuilds only
 * the path to it.
 */
export function mapTree(n: LayoutNode, fn: (n: LayoutNode) => LayoutNode | undefined): LayoutNode | undefined {
  if (n.kind === 'split') {
    let children: LayoutNode[] | undefined;
    for (let i = 0; i < n.children.length; i++) {
      const c = n.children[i];
      const k = mapTree(c, fn);
      if (k !== c && !children) children = n.children.slice(0, i) as LayoutNode[];
      if (children && k) children.push(k);
    }
    return fn(children ? { ...n, children } : n);
  }
  if (n.kind === 'main' && (n.root || n.bands)) {
    // Into the main area's region and bands (shell §2.1); a band's group removed, no band.
    const root = n.root && mapTree(n.root, fn);
    let bands: BandNode[] | undefined;
    const list = n.bands;
    for (let i = 0; list && i < list.length; i++) {
      const b = fn(list[i]);
      if (b !== list[i] && !bands) bands = list.slice(0, i) as BandNode[];
      if (bands && b?.kind === 'group') bands.push(b as BandNode);
    }
    const same = root === n.root && !bands;
    return fn(same ? n : clean({ ...n, root, bands: bands ? (bands.length ? bands : undefined) : n.bands }));
  }
  return fn(n);
}

/** Maps every group, docked and in windows; the layout as it is when `fn` returns every group as it was. */
function mapGroups(layout: ShellLayout, fn: (g: GroupNode) => GroupNode | undefined): ShellLayout {
  const root = mapTree(layout.root, (n) => (n.kind === 'group' ? fn(n) : n)) ?? { kind: 'main', id: 'main' };
  let windows: WindowNode[] | undefined;
  for (let i = 0; i < layout.windows.length; i++) {
    const w = layout.windows[i];
    const g = fn(w.group);
    if (g !== w.group && !windows) windows = layout.windows.slice(0, i) as WindowNode[];
    if (windows && g) windows.push(g === w.group ? w : { ...w, group: g });
  }
  if (root === layout.root && !windows) return layout;
  return { ...layout, root, windows: windows ?? layout.windows };
}

/** The layout without `ref` in any group (a group left empty goes, a split left with one child collapses). */
export function removeView(layout: ShellLayout, ref: ViewRef): ShellLayout {
  return normalize(
    mapGroups(layout, (g) =>
      g.views.includes(ref)
        ? { ...g, views: g.views.filter((v) => v !== ref), active: g.active === ref ? undefined : g.active }
        : g,
    ),
  );
}

/**
 * `ref` placed at `target` (moved, if it is somewhere), and made its group's active view; unchecked (`moveTarget` checks
 * a move against the rules first). A group the move makes gets `id` (default the next of `seq`). The layout as it is
 * when the target is not there.
 */
export function moveView(layout: ShellLayout, ref: ViewRef, target: DockTarget, id?: string): ShellLayout {
  if (target.kind === 'edge') return moveToEdge(layout, ref, target.home, { ...target, id });
  if (target.kind === 'band') return moveToBand(layout, ref, target, id);
  if (target.kind === 'split') id ??= keptId(layout, ref, homeOf(layout, target.node));
  // Into its own group, at an index: a reorder.
  const from = findView(layout, ref);
  let next = from ? withoutViewKeepingGroups(layout, ref) : layout;
  let seq = next.seq;
  if (target.kind === 'tab') {
    const place = findGroup(next, target.group);
    if (!place) return layout;
    next = mapGroups(next, (g) => {
      if (g.id !== target.group) return g;
      const views = [...g.views];
      const at = target.index === undefined ? views.length : Math.max(0, Math.min(views.length, target.index));
      views.splice(at, 0, ref);
      return { ...g, views, active: ref, fold: undefined };
    });
  } else if (target.kind === 'float') {
    const wid = id ?? `w${seq++}`;
    const top = layout.windows.reduce((m, w) => Math.max(m, w.z), 0);
    next = {
      ...next,
      seq,
      windows: [
        ...next.windows,
        { group: { kind: 'group', id: wid, views: [ref], active: ref }, rect: target.rect, z: top + 1 },
      ],
    };
  } else {
    // Never outside an edge container (shell §2): the layout as it is, as for a target not there.
    if (target.kind === 'split' && splitsOutside(layout.root, target.node, target.side)) return layout;
    const of = target.kind === 'region' ? 'content' : target.node;
    const group: GroupNode = { kind: 'group', id: id ?? `g${seq++}`, views: [ref], active: ref, size: target.size };
    const dir = target.side === 'left' || target.side === 'right' ? 'row' : 'column';
    const before = target.side === 'left' || target.side === 'top';
    // Beside the app's content in a region with no tree yet: the tree starts as the content alone.
    if (of === 'content' && !mainNode(next).root) {
      next = {
        ...next,
        root: mapTree(next.root, (n) => (n.kind === 'main' ? { ...n, root: { kind: 'content', id: 'content' } } : n))!,
      };
    }
    let placed = false;
    const root = mapTree(next.root, (n) => {
      if (n.id !== of || placed) return n;
      placed = true;
      const children = before ? [group, withoutSize(n)] : [withoutSize(n), group];
      const size = n.kind === 'group' || n.kind === 'split' ? n.size : undefined;
      // The main area's node holds its region: beside it is beside the whole main area (its region goes with it).
      return { kind: 'split', id: `s${seq++}`, dir, children, size };
    });
    if (!placed) return layout;
    next = { ...next, root: root!, seq };
  }
  return normalize({ ...next, seq: Math.max(seq, next.seq), hidden: next.hidden.filter((v) => v !== ref) });
}

/**
 * `ref` into the edge container at `home` (shell §2, docking L1): a new group in it at `index` (default the end), or the
 * container made at its side, `size` px (default `DefaultColumnSize` at the sides, `DefaultBottomSize` at the bottom);
 * the bottom group joined (at `index` of its views) when there is one. Its new group's id `id`, default the next.
 */
export function moveToEdge(
  layout: ShellLayout,
  ref: ViewRef,
  home: Home,
  options: { readonly index?: number; readonly size?: number; readonly id?: string } = {},
): ShellLayout {
  const joins = home === 'bottom' ? bottomGroup(layout) : undefined;
  if (joins) return moveView(layout, ref, { kind: 'tab', group: joins.id, index: options.index });
  const next = findView(layout, ref) ? withoutViewKeepingGroups(layout, ref) : layout;
  let seq = next.seq;
  const id = options.id ?? keptId(layout, ref, home) ?? `g${seq++}`;
  const group: GroupNode = { kind: 'group', id, views: [ref], active: ref };
  const size = options.size ?? (home === 'bottom' ? DefaultBottomSize : DefaultColumnSize);
  const root = withEdge(next.root, home, group, options.index, size, () => `s${seq++}`);
  return normalize({ ...next, root, seq, hidden: next.hidden.filter((v) => v !== ref) });
}

/**
 * The id a group a move makes keeps (docking L2): that of the group `ref` leaves, when `ref` was its one view and the new
 * group lands in the same edge container (`home`). The edges' well-known ids (`right`, `left`) stay across moves, and a
 * move onto its own place comes out the same.
 */
function keptId(layout: ShellLayout, ref: ViewRef, home: Home | undefined): string | undefined {
  const from = findView(layout, ref);
  if (!home || !from || from.window || from.group.views.length !== 1) return undefined;
  return homeOf(layout, from.group.id) === home ? from.group.id : undefined;
}

/**
 * `ref` laid along an edge of the content (shell §2.1, Bands), last in that edge's stack (farthest from the edge) or at
 * `index` in it; a band there already keeps its place. A band moved from another edge keeps its mode, and its kept size while its axis stays
 * (a height at the top or the bottom, a width at the sides); unfolded and shown, as every move shows what it moves.
 */
export function moveToBand(
  layout: ShellLayout,
  ref: ViewRef,
  { edge, size, mode, index }: Omit<Extract<DockTarget, { kind: 'band' }>, 'kind'>,
  id?: string,
): ShellLayout {
  const from = findView(layout, ref)?.group;
  const was = from && 'edge' in from ? (from as BandNode) : undefined;
  const hidden = layout.hidden.filter((v) => v !== ref);
  if (was?.edge === edge) {
    const kept = size === undefined ? was.size : Math.max(MinBandSize, Math.round(size));
    const l = setBand(layout, ref, { size: kept, folded: undefined });
    return hidden.length === layout.hidden.length ? l : normalize({ ...l, hidden });
  }
  const next = from ? withoutViewKeepingGroups(layout, ref) : layout;
  let seq = next.seq;
  const across = (s: Side) => s === 'top' || s === 'bottom';
  const kept = size ?? (was && across(was.edge) === across(edge) ? was.size : undefined);
  const band: BandNode = clean({
    kind: 'group' as const,
    id: id ?? `b${seq++}`,
    views: [ref],
    active: ref,
    edge,
    mode: mode ?? was?.mode,
    size: kept === undefined ? undefined : Math.max(MinBandSize, Math.round(kept)),
  });
  const bands = [...(mainNode(next).bands ?? [])];
  const after = index === undefined ? undefined : bands.filter((b) => b.edge === edge)[index];
  bands.splice(after ? bands.indexOf(after) : bands.length, 0, band);
  const root = mapTree(next.root, (n) => (n.kind === 'main' ? { ...n, bands } : n))!;
  return normalize({ ...next, root, seq, hidden });
}

/** What a band keeps (shell §2.1, Bands): its mode, its kept size (undefined: it fits), whether it is folded. */
export interface BandPatch {
  readonly mode?: BandNode['mode'];
  readonly size?: number;
  readonly folded?: true;
}

/**
 * The band `ref` lies in with `patch` applied (a field given as undefined is cleared: the kept size forgotten, unfolded);
 * the layout as it is when `ref` lies in no band or nothing changes.
 */
export function setBand(layout: ShellLayout, ref: ViewRef, patch: Partial<BandPatch>): ShellLayout {
  const g = findView(layout, ref)?.group;
  if (!g || !('edge' in g)) return layout;
  const b = g as BandNode;
  const next = clean({ ...b, ...patch }) as BandNode;
  if (next.mode === b.mode && next.size === b.size && next.folded === b.folded) return layout;
  return normalize(mapGroups(layout, (x) => (x === b ? next : x)));
}

/**
 * The band `ref` lies in one step nearer its edge (before the band before it at that edge that `peer` says stacks with
 * it: the same mode, shell §2.1, Bands; default any); as it is when first.
 */
export function bandNearer(
  layout: ShellLayout,
  ref: ViewRef,
  peer: (a: BandNode, b: BandNode) => boolean = () => true,
): ShellLayout {
  const bands = mainNode(layout).bands;
  const i = bands?.findIndex((b) => b.views.includes(ref)) ?? -1;
  if (!bands || i < 0) return layout;
  for (let j = i - 1; j >= 0; j--) {
    if (bands[j].edge !== bands[i].edge || !peer(bands[j], bands[i])) continue;
    const list = [...bands];
    const [b] = list.splice(i, 1);
    list.splice(j, 0, b);
    const root = mapTree(layout.root, (n) => (n.kind === 'main' ? { ...n, bands: list } : n))!;
    return normalize({ ...layout, root });
  }
  return layout;
}

/** `ref` out of its group, the group kept even when empty (a move into it, or next to it, still finds it). */
function withoutViewKeepingGroups(layout: ShellLayout, ref: ViewRef): ShellLayout {
  return mapGroups(layout, (g) =>
    g.views.includes(ref)
      ? { ...g, views: g.views.filter((v) => v !== ref), active: g.active === ref ? undefined : g.active }
      : g,
  );
}

/**
 * Whether `ref` is on screen in the layout: placed, not hidden, its group's open view, in a window or docked (in the
 * right column only while the rail shows it). What the layers and the view's `visible` flag do is the model's.
 */
export function viewOpen(layout: ShellLayout, ref: ViewRef): boolean {
  const place = findView(layout, ref);
  if (!place || layout.hidden.includes(ref) || place.group.active !== ref || place.group.fold) return false;
  return !!place.window || layout.rail || !inRightColumn(layout, place.group.id);
}

/** `ref` its group's active view (its group opened, the view shown again if it was hidden). */
export function selectView(layout: ShellLayout, ref: ViewRef): ShellLayout {
  if (!findView(layout, ref)) return layout;
  const hidden = layout.hidden.filter((v) => v !== ref);
  return normalize({
    ...mapGroups({ ...layout, hidden }, (g) => (g.views.includes(ref) ? { ...g, active: ref, fold: undefined } : g)),
    hidden,
  });
}

/** A group's active view and fold set as they are given (placing a view is not opening it). */
export function setGroupState(
  layout: ShellLayout,
  groupId: string,
  active: ViewRef | undefined,
  fold: GroupFold | undefined,
): ShellLayout {
  return normalize(mapGroups(layout, (g) => (g.id === groupId ? { ...g, active, fold } : g)));
}

/** A group folded (`fold`: by whom, shell §2, Folds) or opened (undefined); every docked group folds (shell §3.3). */
export function setFold(layout: ShellLayout, groupId: string, fold: GroupFold | undefined): ShellLayout {
  return normalize(mapGroups(layout, (g) => (g.id === groupId ? { ...g, fold } : g)));
}

/** A pane's kept length across its side (shell §2.1, A pane as long as its content): at least `MinAcrossSize`; none fits. */
export function setAcross(layout: ShellLayout, groupId: string, px: number | undefined): ShellLayout {
  const across = px === undefined ? undefined : Math.max(MinAcrossSize, Math.round(px));
  return mapGroups(layout, (g) => {
    if (g.id !== groupId || g.across === across) return g;
    if (across !== undefined) return { ...g, across };
    const { across: _, ...rest } = g;
    return rest;
  });
}

/**
 * A docked node's size (px, the node that takes the rest has none): at least `MinGroupSize` across (a docked width), a
 * pane's `MinPaneSize` in the main area's region and down a column (a height: a column's groups, the bottom group); a
 * band's kept size at least `MinBandSize`.
 */
export function resizeNode(layout: ShellLayout, id: string, size: number): ShellLayout {
  // a band keeps the size it is given (shell §2.1, Bands): one line at least, its cap the geometry's
  const band = mainNode(layout).bands?.find((b) => b.id === id);
  if (band) return setBand(layout, band.views[0], { size: Math.max(MinBandSize, Math.round(size)) });
  const parent = layoutIndex(layout).parents.get(id);
  const height = parent?.kind === 'split' && parent.dir === 'column';
  const s = Math.max(height || regionHas(layout, id) ? MinPaneSize : MinGroupSize, Math.round(size));
  // In a grid's line: the cell at the same place in every line resizes with it (the line across moves as one).
  const peers = gridPeers(layout, id);
  const root = mapTree(layout.root, (n) =>
    (n.id === id || peers.includes(n.id)) &&
    (n.kind === 'group' || n.kind === 'split') &&
    n.size !== undefined &&
    n.size !== s
      ? { ...n, size: s }
      : n,
  );
  return root === layout.root ? layout : normalize({ ...layout, root: root! });
}

/** Several docked nodes' sizes at once (px; a node that takes the rest keeps none; the level's least size kept). */
export function setSizes(layout: ShellLayout, sizes: ReadonlyMap<string, number>): ShellLayout {
  const root = mapTree(layout.root, (n) => {
    const s = sizes.get(n.id);
    return s !== undefined && (n.kind === 'group' || n.kind === 'split') && n.size !== undefined && n.size !== s
      ? { ...n, size: s }
      : n;
  });
  return root === layout.root ? layout : normalize({ ...layout, root: root! });
}

const NoPeers: readonly string[] = [];

/** The ids of the cells at the same place as `id` in the other lines of its grid (none outside a grid; indexed). */
export function gridPeers(layout: ShellLayout, id: string): readonly string[] {
  return layoutIndex(layout).gridPeers.get(id) ?? NoPeers;
}

/**
 * The main area's region as a grid (shell §2.1): its panes that show (the app's content first, then the docked groups
 * in order, or in `order` by their views; `shows`, default every group) in `columns` columns (default the square root,
 * rounded up), filled top to bottom; equal sizes over `area` (px: the region's box, the free rectangle under `over`). A full grid is lined up (`grid`); one with a short last column is not (its lines
 * would not match). A group that does not show (its views flagged off) keeps a place after the grid, taking no room.
 */
export function arrangeGrid(
  layout: ShellLayout,
  area: { width: number; height: number },
  columns?: number,
  shows: (g: GroupNode) => boolean = () => true,
  order?: readonly ViewRef[],
): ShellLayout {
  const main = mainNode(layout);
  if (!main.root) return layout;
  const panes: LayoutNode[] = [];
  const rest: LayoutNode[] = [];
  const walk = (n: LayoutNode) => {
    if (n.kind === 'split') for (const c of n.children) walk(c);
    else if (n.kind === 'content') panes.unshift(withoutSize(n));
    else if (n.kind === 'group') (shows(n) ? panes : rest).push(withoutSize(n));
  };
  walk(main.root);
  // the cells in `order` (shell §2.1, A grid over the free rectangle: `grid`), after the content, the rest after them
  if (order) {
    const at = (n: LayoutNode) => {
      const i = n.kind === 'group' ? order.indexOf(n.active ?? n.views[0]) : -1;
      return n.kind === 'content' ? -1 : i < 0 ? order.length : i;
    };
    panes.sort((a, b) => at(a) - at(b));
  }
  const cols = Math.max(1, Math.min(panes.length, Math.round(columns ?? Math.ceil(Math.sqrt(panes.length)))));
  const rows = Math.ceil(panes.length / cols);
  const width = Math.round(area.width / cols) || DefaultGroupSize;
  const height = Math.round(area.height / rows) || DefaultGroupSize;
  let seq = layout.seq;
  const lines: LayoutNode[] = [];
  for (let c = 0; c < cols; c++) {
    const cells = panes.slice(c * rows, (c + 1) * rows).map((p) => ({ ...p, size: height }) as LayoutNode);
    if (!cells.length) continue;
    lines.push(
      cells.length === 1
        ? ({ ...cells[0], size: width } as LayoutNode)
        : { kind: 'split', id: `s${seq++}`, dir: 'column', children: cells, size: width },
    );
  }
  lines.push(...rest);
  const root: LayoutNode =
    lines.length === 1 ? lines[0] : { kind: 'split', id: `s${seq++}`, dir: 'row', children: lines, grid: true };
  const next = mapTree(layout.root, (n) => (n.kind === 'main' ? { ...n, root } : n))!;
  return normalize({ ...layout, root: next, seq });
}

export function setWindowRect(layout: ShellLayout, groupId: string, rect: Rect): ShellLayout {
  return normalize({ ...layout, windows: layout.windows.map((w) => (w.group.id === groupId ? { ...w, rect } : w)) });
}

/** The window on top of the others. */
export function raiseWindow(layout: ShellLayout, groupId: string): ShellLayout {
  const top = layout.windows.reduce((m, w) => Math.max(m, w.z), 0);
  const w = layout.windows.find((x) => x.group.id === groupId);
  if (!w || w.z === top) return layout;
  return normalize({ ...layout, windows: layout.windows.map((x) => (x === w ? { ...x, z: top + 1 } : x)) });
}

/** `layout` with the views of `hidden` that it still places hidden again (after moves, which show what they move). */
export function keepHidden(layout: ShellLayout, hidden: readonly ViewRef[]): ShellLayout {
  const placed = new Set(placedViews(layout));
  const again = hidden.filter((v) => placed.has(v) && !layout.hidden.includes(v));
  return again.length ? normalize({ ...layout, hidden: [...layout.hidden, ...again] }) : layout;
}

/** Whether a docked group is in the right column (the rail's group and those under it). */
export function inRightColumn(layout: ShellLayout, groupId: string): boolean {
  return layoutIndex(layout).rightGroups.has(groupId);
}

/** Moves a view one place up or down among the docked groups of its column (Move up, Move down). */
export function moveInColumn(layout: ShellLayout, ref: ViewRef, dir: -1 | 1): ShellLayout {
  const target = moveInColumnTarget(layout, ref, dir);
  return target ? moveView(layout, ref, target) : layout;
}

/** Where Move up or Move down puts a view: the tabs of the group above or below its own in its column, if any. */
export function moveInColumnTarget(layout: ShellLayout, ref: ViewRef, dir: -1 | 1): DockTarget | undefined {
  const place = findView(layout, ref);
  if (!place || place.window) return undefined;
  const column = columnOf(layout, place.group.id);
  if (!column) return undefined;
  const groups = column.children.filter((c): c is GroupNode => c.kind === 'group');
  const to = groups[groups.findIndex((g) => g.id === place.group.id) + dir];
  return to && { kind: 'tab', group: to.id };
}

/** The column split a docked group is in, if it is in one. */
export function columnOf(layout: ShellLayout, groupId: string): SplitNode | undefined {
  return layoutIndex(layout).columns.get(groupId);
}

export function setHidden(layout: ShellLayout, ref: ViewRef, hidden: boolean): ShellLayout {
  if (layout.hidden.includes(ref) === hidden) return layout;
  const list = layout.hidden.filter((v) => v !== ref);
  return normalize({ ...layout, hidden: hidden ? [...list, ref] : list });
}

export function setRail(layout: ShellLayout, shown: boolean): ShellLayout {
  return layout.rail === shown ? layout : { ...layout, rail: shown };
}
