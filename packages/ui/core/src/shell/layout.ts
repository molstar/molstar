/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The shell's layout (shell §2): a value, and pure functions on it. A tree whose leaves are groups of views and the one
// main area, its inner nodes splits; beside it the floating windows (each a group with a rectangle). The main area is
// itself a region (shell §2.1): without a tree it is the app's content alone; with one, a tree of the same groups and
// splits around the one `content` leaf (the app's own main view), so views dock beside the app's stage, a stage is a
// view, and the stage splits. Every operation returns a new layout that keeps the invariants (`normalize`), so the model
// only ever holds a valid one, and a stored one comes back through `validateLayout`.

export {
  type ViewRef,
  LayoutVersion,
  type GroupFold,
  type GroupNode,
  type MainNode,
  type BandMode,
  type BandNode,
  type ContentNode,
  type SplitNode,
  type LayoutNode,
  type Rect,
  type WindowNode,
  type ShellLayout,
  RightGroup,
  MinGroupSize,
  MinPaneSize,
  MinAcrossSize,
  MinMainSize,
  RailWidth,
  DefaultGroupSize,
  DefaultColumnSize,
  DefaultBottomSize,
  type Home,
  type Side,
  type DockTarget,
  DefaultSplitSize,
  DefaultWindowSize,
  MinBandSize,
  BandMaxShare,
  DefaultBandSize,
  MinWindow,
  defaultLayout,
} from './layout-types.js';
export { containsLeaf } from './layout-tree.js';
export { acrossAxis } from './pane-across.js';
export {
  type LayoutIndex,
  layoutIndex,
  type ViewPlace,
  dockedGroups,
  mainNode,
  nodeOf,
  regionHas,
  inRegion,
  allGroups,
  stacked,
  findView,
  findGroup,
  placedViews,
  railGroup,
  rightColumn,
  containsMain,
  isBand,
  bandOf,
  bandsOf,
} from './layout-index.js';
export { normalize } from './layout-normalize.js';
export { type EdgeNodes, edgeNodes, edgeOf, homeOf, bottomGroup } from './layout-edges.js';
export {
  removeView,
  moveView,
  moveToEdge,
  viewOpen,
  selectView,
  setGroupState,
  setFold,
  resizeNode,
  setAcross,
  setSizes,
  gridPeers,
  arrangeGrid,
  setWindowRect,
  raiseWindow,
  keepHidden,
  inRightColumn,
  moveInColumn,
  moveInColumnTarget,
  columnOf,
  setHidden,
  setRail,
  setBand,
  bandNearer,
} from './layout-ops.js';
export { validateLayout } from './layout-persist.js';
export { moveTarget, moveGroup } from './layout-move.js';
export { type ViewMoves, type MoveRules, type Refusal, NoRules, isRefusal, moveRefusal } from './move-rules.js';
export {
  clampRect,
  type AreaCorner,
  cornerRect,
  CascadeStep,
  WindowMargin,
  placeWindow,
  type FreeCornerOptions,
  freeCorner,
} from './layout-geometry.js';
