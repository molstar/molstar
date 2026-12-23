/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  DefaultBottomSize,
  DefaultColumnSize,
  findGroup,
  findView,
  type Home,
  moveToEdge,
  moveView,
  RightGroup,
  type ShellLayout,
  type Side,
  setFold,
  setGroupState,
  setHidden,
  type ViewRef,
} from './layout.js';
import {
  DefaultBandEdges,
  isLayerHome,
  isShownHome,
  type ShellOptions,
  type ShellViewDef,
  regionSizeOf,
  UnmeasuredArea,
  type ShowOptions,
} from './shell-types.js';
import type { PartHome } from './shell-part.js';
import { orderOf } from './view-registry.js';
import type { ShellLabels } from './shell-labels.js';

/** What placing a view reads of the model: the view registry and the edge containers' sizes. */
export interface PlacementHost {
  view(id: string): ShellViewDef | undefined;
  /** An edge container's size when it is made (px; `ShellOptions.sizes`). */
  readonly sizes: Readonly<Record<Home, number>>;
  /** What a part does with a view of its home (`PartModel.homes`); none: a docked home, or its part is not there. */
  home(home: string | undefined): PartHome | undefined;
  /** Whether the shell has a part (`ShellModel.hasPart`). */
  hasPart(id: string): boolean;
  /** The free rectangle now: a stage view's share is of it (shell §2.1, A placed view's size by side). */
  readonly free?: () => { readonly width: number; readonly height: number };
}

/** What placing reads of the model, from its options (`sizes`, `top`) and its view registry. */
export function placementOf(
  view: PlacementHost['view'],
  options: ShellOptions,
  parts: Pick<PlacementHost, 'home' | 'hasPart'>,
  free?: PlacementHost['free'],
): PlacementHost {
  const sizes = options.sizes;
  return {
    ...parts,
    view,
    sizes: {
      left: sizes?.left ?? DefaultColumnSize,
      right: sizes?.right ?? DefaultColumnSize,
      bottom: sizes?.bottom ?? DefaultBottomSize,
    },
    free,
  };
}

const isHome = (home: string): home is Home => home === 'left' || home === 'right' || home === 'bottom';

/** Every single view with a docked home that the layout does not have, placed at its home by its order. */
export function placeMissing(host: PlacementHost, layout: ShellLayout, defs: readonly ShellViewDef[]): ShellLayout {
  let l = layout;
  for (const d of defs) {
    if ((d.instances ?? 'single') !== 'single' || isLayerHome(d.home) || isShownHome(d.home)) continue;
    // a part's own home: shown when it is asked for
    if (host.home(d.home)) continue;
    if (findView(l, d.id)) continue;
    l = placeAtHome(host, l, d.id, d, false);
    if (d.onDemand) l = setHidden(l, d.id, true);
  }
  return l;
}

/**
 * `ref` into a docked group (`into`, default its def's home: a group, else the right group; a `stage` home is the main
 * area's region, a part's home what the part does), at its order; a group that is not there is made: `left`, `right` and `bottom` at their side
 * of the shell (shell §2, homes), any other beside the main area, on its right.
 */
export function placeAtHome(
  host: PlacementHost,
  layout: ShellLayout,
  ref: ViewRef,
  def: ShellViewDef,
  activate: boolean,
  into?: string,
  options: ShowOptions = {},
): ShellLayout {
  if (into === undefined) {
    const own = host.home(def.home);
    if (own?.place) return own.place(layout, ref, def, options);
    if (def.home === 'stage') return placeInStage(host, layout, ref, def);
  }
  const home = into ?? (def.home && !isLayerHome(def.home) && !isShownHome(def.home) ? def.home : RightGroup);
  const place = findGroup(layout, home);
  let l: ShellLayout;
  if (place) {
    const views = place.group.views;
    const order = orderOf(def);
    let index = views.length;
    for (let i = 0; i < views.length; i++) {
      const o = orderOf(host.view(views[i]));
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

/** A view with a home in the main area's region, placed there (shell §2.1): beside the content. */
function placeInStage(host: PlacementHost, layout: ShellLayout, ref: ViewRef, def: ShellViewDef): ShellLayout {
  const side = def.region?.side ?? 'right';
  const size = regionSizeOf(def.region?.size, side, host.free?.() ?? UnmeasuredArea);
  return moveView(layout, ref, { kind: 'region', side, size });
}

/** The edge a band of `def` lies at first (`placements.edges`; shell §2.1, Bands). */
export function bandEdge(def: ShellViewDef): Side {
  return bandEdges(def)[0] ?? 'top';
}

/** The edges `def`'s view may lie at as a band. */
export const bandEdges = (def: ShellViewDef): readonly Side[] => def.placements?.edges ?? DefaultBandEdges;

/** A reason as it is now: a plain value, or a state's (or a state holder's) value; a bare stream reads as none. */
export function reasonNow(r: unknown): string | undefined {
  if (typeof r === 'string') return r || undefined;
  if (!r || typeof r !== 'object') return undefined;
  const state = 'asReadonly' in r ? (r as { asReadonly: unknown }).asReadonly : r;
  const v = state && typeof state === 'object' && 'value' in state ? (state as { value: unknown }).value : undefined;
  return typeof v === 'string' && v ? v : undefined;
}

/** Why `def`'s view may not lie at `edge` as a band (shell §2.1, Bands): its own words, else the shell's; none: it may. */
export function offEdge(def: ShellViewDef, edge: Side, t: ShellLabels): string | undefined {
  if (bandEdges(def).includes(edge)) return undefined;
  return reasonNow(def.placements?.offEdge) ?? t.notAtEdge(def.title, edge);
}
