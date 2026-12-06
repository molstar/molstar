/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  clampRect,
  DefaultBottomSize,
  DefaultColumnSize,
  DefaultTopSize,
  DefaultWindowSize,
  findGroup,
  findView,
  type Home,
  moveToEdge,
  moveToTop,
  moveView,
  RightGroup,
  type Rect,
  type ShellLayout,
  type Side,
  setFold,
  setGroupState,
  setHidden,
  stacked,
  type ViewRef,
  placeWindow,
  freeCorner,
} from './layout.js';
import {
  DefaultBandEdges,
  isLayerHome,
  isShownHome,
  type ShellMode,
  type ShellOptions,
  type ShellViewDef,
  type TopMode,
  UnmeasuredArea,
  type WindowCorners,
} from './shell-types.js';

/** What placing a view reads of the model: the view registry, the edge containers' sizes and the `top` option. */
export interface PlacementHost {
  view(id: string): ShellViewDef | undefined;
  /** An edge container's size when it is made (px; `ShellOptions.sizes`). */
  readonly sizes: Readonly<Record<Home, number>>;
  readonly top: TopMode;
  /** Where a window with no kept place opens (`ShellOptions.windowCorners`). */
  readonly corners?: WindowCorners;
}

/** What placing reads of the model, from its options (`sizes`, `top`) and its view registry. */
export function placementOf(view: PlacementHost['view'], options: ShellOptions): PlacementHost {
  const sizes = options.sizes;
  return {
    view,
    sizes: {
      left: sizes?.left ?? DefaultColumnSize,
      right: sizes?.right ?? DefaultColumnSize,
      bottom: sizes?.bottom ?? DefaultBottomSize,
    },
    top: options.top ?? 'split',
    corners: options.windowCorners,
  };
}

const isHome = (home: string): home is Home => home === 'left' || home === 'right' || home === 'bottom';

/** What a new window's rectangle reads of the model. */
export interface WindowHost {
  readonly area: { readonly width: number; readonly height: number };
  readonly lastRects: ReadonlyMap<ViewRef, Rect>;
  readonly mode: ShellMode;
  readonly layout: ShellLayout;
}

/** Every single view with a docked home that the layout does not have, placed at its home by its order. */
export function placeMissing(host: PlacementHost, layout: ShellLayout, defs: readonly ShellViewDef[]): ShellLayout {
  let l = layout;
  for (const d of defs) {
    if ((d.instances ?? 'single') !== 'single' || isLayerHome(d.home) || isShownHome(d.home)) continue;
    if (findView(l, d.id)) continue;
    l = placeAtHome(host, l, d.id, d, false);
    if (d.onDemand) l = setHidden(l, d.id, true);
  }
  return l;
}

/**
 * `ref` into a docked group (`into`, default its def's home: a group, else the right group; a `stage` or `top` home is
 * the main area's region), at its order; a group that is not there is made: `left`, `right` and `bottom` at their side
 * of the shell (shell §2, homes), any other beside the main area, on its right.
 */
export function placeAtHome(
  host: PlacementHost,
  layout: ShellLayout,
  ref: ViewRef,
  def: ShellViewDef,
  activate: boolean,
  into?: string,
): ShellLayout {
  if (into === undefined && (def.home === 'stage' || def.home === 'top' || def.home === 'band')) {
    return placeInStage(host, layout, ref, def);
  }
  const home = into ?? (def.home && !isLayerHome(def.home) && !isShownHome(def.home) ? def.home : RightGroup);
  const place = findGroup(layout, home);
  let l: ShellLayout;
  if (place) {
    const views = place.group.views;
    const order = def.order ?? Number.POSITIVE_INFINITY;
    let index = views.length;
    for (let i = 0; i < views.length; i++) {
      const o = host.view(views[i])?.order ?? Number.POSITIVE_INFINITY;
      if (o > order) {
        index = i;
        break;
      }
    }
    l = moveView(layout, ref, { kind: 'tab', group: home, index });
    // Placing is not opening: the group keeps showing what it showed, folded or not.
    if (!activate) l = setGroupState(l, home, place.group.active ?? ref, place.group.fold);
  } else {
    // Made here (shell §2, homes): a named home at its side (the default layout has none), at the option's size;
    // another group beside the main area, on its right, a column's width.
    l = isHome(home)
      ? moveToEdge(layout, ref, home, { id: home, size: host.sizes[home] })
      : moveView(layout, ref, { kind: 'split', node: 'main', side: 'right', size: host.sizes.right }, home);
    // The default layout folds nothing at the left and the bottom (shell §2, Folds: a part's fold only by `rest`); the
    // right group (the rail's) is folded by its part until a view of it is shown: the rail shows its buttons.
    if (!activate && home !== 'left' && home !== 'bottom') l = setFold(l, findView(l, ref)!.group.id, { by: 'part' });
  }
  return l;
}

/**
 * A view with a home in the main area's region, placed there (shell §2.1): beside the content, on its top, or a band at
 * its first edge.
 */
function placeInStage(host: PlacementHost, layout: ShellLayout, ref: ViewRef, def: ShellViewDef): ShellLayout {
  const size = def.region?.size;
  if (def.home === 'band') return moveView(layout, ref, { kind: 'band', edge: bandEdge(def) });
  if (def.home === 'top') {
    return host.top === 'split'
      ? moveView(layout, ref, { kind: 'region', side: 'top', size: size ?? DefaultTopSize })
      : moveToTop(layout, ref);
  }
  return moveView(layout, ref, { kind: 'region', side: def.region?.side ?? 'right', size });
}

/** The edge a band of `def` lies at first (`placements.edges`; shell §2.1, Bands). */
export function bandEdge(def: ShellViewDef): Side {
  return (def.placements?.edges ?? DefaultBandEdges)[0] ?? 'top';
}

/**
 * A new window's rectangle (shell §2, window geometry): its last this session, else beside `anchorRect`, else
 * cascaded; embedded at 0.8 of its size; at least its `minSize` (`fitWindows` keeps it so).
 */
export function newWindowRect(
  host: WindowHost,
  ref: ViewRef,
  def: ShellViewDef,
  anchorRect?: Rect,
  corners?: WindowCorners,
): Rect {
  const area = host.area.width ? host.area : UnmeasuredArea;
  const last = def.remember === false ? undefined : (host.lastRects.get(ref) ?? host.layout.places?.[ref]);
  if (last) return clampRect(last, area);
  const size = def.size ?? DefaultWindowSize;
  const k = host.mode === 'embedded' ? 0.8 : 1;
  const min = def.minSize;
  const scaled = {
    width: Math.max(Math.round(size.width * k), min?.width ?? 0),
    height: Math.max(Math.round(size.height * k), min?.height ?? 0),
  };
  const existing = stacked(host.layout).map((w) => w.rect);
  if (corners && !anchorRect) {
    const free = freeCorner(area, scaled, [...corners.occupied(), ...existing], corners);
    if (free) return free;
  }
  return placeWindow(scaled, area, existing, anchorRect);
}
