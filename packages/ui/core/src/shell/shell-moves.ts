/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import {
  DefaultSplitSize,
  bandOf,
  type DockTarget,
  findGroup,
  findView,
  inRegion,
  inRightColumn,
  isRefusal,
  type MoveRules,
  moveGroup,
  moveInColumnTarget,
  moveRefusal,
  moveTarget,
  moveView,
  raiseWindow,
  type Rect,
  type Refusal,
  removeView,
  selectView,
  setFold,
  setHidden,
  setRail,
  type ShellLayout,
  type Side,
  type ViewRef,
} from './layout.js';
import { foldPlace, unfoldColumn, unfoldGroup } from './folds.js';
import { bandEdge, newWindowRect, type PlacementHost, placeAtHome, type WindowHost } from './view-placement.js';
import { isLayerHome, isShownHome, type ShellMode, type ShellViewDef, type ShowOptions } from './shell-types.js';
import { orderOf } from './view-registry.js';

/**
 * Writes an operation of the layout: `op` as a function of the layout it is given, or why not. It is asked of the layout
 * shown, and of the layout without holds where something is held (shell §2, Holds), so it reads nothing else of the
 * layout. Undefined when written, else the refusal.
 */
export type LayoutWrite = (op: (l: ShellLayout) => ShellLayout | Refusal, reveal?: ViewRef) => Refusal | undefined;

/** What the moves read of the model and do to it. */
export interface MovesHost {
  readonly layout: ReadonlyState<ShellLayout>;
  /** The model's one way to write an operation (`LayoutWrite`; `reveal`: the view moved, shown where it lands). */
  readonly write: LayoutWrite;
  /** The layout without what holds changed of it: the window rectangles kept are its. */
  unheld(): ShellLayout;
  view(id: string): ShellViewDef | undefined;
  readonly placement: PlacementHost;
  /** What a new window's rectangle reads of the main area: its size and the mode (`ShellChrome`'s states). */
  readonly area: ReadonlyState<{ readonly width: number; readonly height: number }>;
  readonly mode: ReadonlyState<ShellMode>;
  /** Each view's last window rectangle this session (a view docked from a window keeps it for its next float). */
  readonly lastRects: Map<ViewRef, Rect>;
  /** Whether a view shows in its strip (`ShellModel.shows`). */
  shows(ref: ViewRef): boolean;
  /** Ends Expand and a maximize (a split shows the panes). */
  showPanes(): void;
}

/**
 * The moves of views and groups (shell §2, docking L2), a collaborator of `ShellModel`: each builds a `DockTarget` and
 * writes `moveTarget`'s layout through the model's one write, or answers its refusal; each under the rules its caller
 * gives (the person's or the app's, docking L1).
 */
export class ShellMoves {
  readonly #host: MovesHost;
  /** The view an on-demand view was shown over in its group (shell §2, hidden views): its ✕ goes back there. */
  readonly #over = new Map<ViewRef, ViewRef>();

  constructor(host: MovesHost) {
    this.#host = host;
  }

  /** What a new window's rectangle reads, as it is now. */
  #windowHost(layout: ShellLayout): WindowHost {
    const h = this.#host;
    return { area: h.area.value, lastRects: h.lastRects, mode: h.mode.value, layout };
  }

  /** A window's rectangle kept for the view's next float, as it is without any hold (shell §2, Holds: never saved). */
  #keepRect(ref: ViewRef): void {
    const w = findView(this.#host.unheld(), ref)?.window;
    if (w) this.#host.lastRects.set(ref, w.rect);
  }

  /**
   * Closes a placed view where it is (shell §2, close; docking L2, one close rule): hidden in its place, kept (a group,
   * the rail's too, an edge container, the region, a window); `show` puts it back there. An instance, and a view whose
   * home places it at `show` (`float`, `stage`), leave the layout (shown again, at their home: the app placed them); a
   * band-home view in its band stays, hidden in place with its edge, mode and kept size (Put back returns it: shell
   * §2.1, Bands), unless it is not remembered (`remember: false`: it leaves); an on-demand view keeps its rule (`#hide`).
   */
  close(ref: ViewRef): void {
    const def = this.#host.view(ref);
    this.#keepRect(ref);
    const over = this.#over.get(ref);
    this.#over.delete(ref);
    this.#host.write((l) => {
      if (!findView(l, ref)) return l;
      // Its subject and focus go with it (`#setLayout`), and so does a maximize of its pane.
      const inBand = def?.home === 'band' && def.remember !== false && !!bandOf(l, ref);
      const leaves = isShownHome(def?.home) && !inBand;
      if (def && (def.instances === 'many' || leaves)) return removeView(l, ref);
      return this.#hide(l, ref, def, over);
    });
  }

  /**
   * A docked view hidden (shell §2, close). An on-demand one that was its group's open view gives its place back to the
   * view it was shown over, while that one still shows in the group; else the group folds (shell §2, hidden views).
   */
  #hide(l: ShellLayout, ref: ViewRef, def: ShellViewDef | undefined, over: ViewRef | undefined): ShellLayout {
    const place = findView(l, ref)!;
    const next = setHidden(l, ref, true);
    if (!def?.onDemand || place.group.active !== ref || place.group.fold) return next;
    if (over && place.group.views.includes(over) && !next.hidden.includes(over) && this.#host.shows(over))
      return selectView(next, over);
    // folded only where it has somewhere to fold to (shell §2, Folds): a pane's group is left as it is
    return foldPlace(next, place.group.id) ? setFold(next, place.group.id, { by: 'person' }) : next;
  }

  /** An on-demand view shown in its place: the view it is shown over is where its ✕ goes back (shell §2). */
  #noteOver(ref: ViewRef, l: ShellLayout): void {
    const place = findView(l, ref);
    if (!place) return;
    const over = place.group.active;
    if (over && over !== ref && !place.group.fold && !l.hidden.includes(over)) this.#over.set(ref, over);
    else if (over !== ref || place.group.fold) this.#over.delete(ref);
  }

  clearOver(): void {
    this.#over.clear();
  }

  /**
   * The layout with `ref` shown (`ShellModel.show`, shell §2): a placed view its group's active one (a window raised, a
   * hidden view back in its place); one not placed at its home (a window for `float`); with `target`, moved there,
   * checked as every move (refused, shown where it is or at home). The rail comes back for a view in its column.
   */
  show(ref: ViewRef, def: ShellViewDef, options: ShowOptions, rules: MoveRules): void {
    if (def.onDemand && !options.target) this.#noteOver(ref, this.#host.layout.value);
    this.#host.write((l) => this.#shown(l, ref, def, options, rules), ref);
  }

  #shown(from: ShellLayout, ref: ViewRef, def: ShellViewDef, options: ShowOptions, rules: MoveRules): ShellLayout {
    const h = this.#host;
    let l = from;
    const place = findView(l, ref);
    if (place && !options.target) {
      // its group opens, and the column it is under when that is folded (shell §2, Folds: `reveal`)
      l = unfoldColumn(selectView(l, ref), place.group.id);
      if (place.window) l = raiseWindow(l, place.window.group.id);
    } else if (options.target) {
      const moved = moveTarget(l, ref, options.target, rules);
      l = !isRefusal(moved) ? moved : place ? selectView(l, ref) : placeAtHome(h.placement, l, ref, def, true);
    } else if (def.home === 'float') {
      l = moveView(l, ref, { kind: 'float', rect: newWindowRect(this.#windowHost(l), ref, def, options.anchorRect) });
    } else {
      l = placeAtHome(h.placement, l, ref, def, true);
    }
    // Shown in the right column while the rail (and the column with it) is hidden: the rail comes back.
    const now = findView(l, ref);
    return l.rail || !now || now.window || !inRightColumn(l, now.group.id) ? l : setRail(l, true);
  }

  /** `ref` to `target`: undefined when it moved, else why not (`Refusal`). */
  move(ref: ViewRef, target: DockTarget, rules: MoveRules): Refusal | undefined {
    return this.#host.write((l) => {
      const next = moveTarget(l, ref, target, rules);
      if (isRefusal(next)) return next;
      if (target.kind !== 'float') this.#keepRect(ref);
      return this.#landed(next, ref, rules);
    }, ref);
  }

  /**
   * Where a moved view landed, its group and column unfolded when the person moved it (shell §2, Folds: a fold unfolds
   * at every explicit act of the person); an app's move keeps the fold (the view gets its button there).
   */
  #landed(l: ShellLayout, ref: ViewRef, rules: MoveRules): ShellLayout {
    const at = rules.person ? findView(l, ref) : undefined;
    return at && !at.window ? unfoldGroup(l, at.group.id) : l;
  }

  /** A group's views to `target` as one, its active view kept (`moveGroup`). */
  moveGroup(group: string, target: DockTarget, rules: MoveRules): Refusal | undefined {
    return this.#host.write((l) => {
      const next = moveGroup(l, group, target, rules);
      if (isRefusal(next)) return next;
      const first = findGroup(l, group)?.group.views[0];
      return first ? this.#landed(next, first, rules) : next;
    });
  }

  float(ref: ViewRef, anchorRect: Rect | undefined, rules: MoveRules): void {
    const def = this.#host.view(ref);
    if (def)
      this.move(
        ref,
        {
          kind: 'float',
          rect: newWindowRect(
            this.#windowHost(this.#host.layout.value),
            ref,
            def,
            anchorRect,
            this.#host.placement.corners,
          ),
        },
        rules,
      );
  }

  /**
   * Into `into` (a docked group's id; default its home): its tabs at the view's order when the group is there, else
   * the group made (`placeAtHome`: a named home at its side, another beside the main area), checked as that move.
   */
  dock(ref: ViewRef, into: string | undefined, rules: MoveRules): void {
    const h = this.#host;
    const def = h.view(ref);
    if (!def) return;
    const l = h.layout.value;
    const target = dockTarget(l, ref, def, (id) => h.view(id), into);
    if (target.kind === 'tab') {
      this.move(ref, target, rules);
      return;
    }
    if (moveRefusal(l, [ref], target, rules, findView(l, ref)?.group.id)) return;
    this.#keepRect(ref);
    h.write((x) => placeAtHome(h.placement, removeView(x, ref), ref, def, true, into), ref);
  }

  /** A window's views into another group (a window docked whole). */
  merge(fromGroup: string, intoGroup: string, rules: MoveRules): void {
    this.moveGroup(fromGroup, { kind: 'tab', group: intoGroup }, rules);
  }

  /**
   * Beside a node of the main area's region (`of`: the content, a region group's id, or a view's ref: its group), on
   * `side`, `size` px; ends Expand and a maximize.
   */
  split(ref: ViewRef, side: Side, of: string, size: number | undefined, rules: MoveRules): void {
    const l = this.#host.layout.value;
    const at = of === 'content' ? of : (findGroup(l, of)?.group.id ?? findView(l, of)?.group.id);
    if (!at || (at !== 'content' && !inRegion(l, at))) return;
    const target: DockTarget =
      at === 'content' ? { kind: 'region', side, size } : { kind: 'split', node: at, side, size };
    if (moveRefusal(l, [ref], target, rules, findView(l, ref)?.group.id)) return;
    this.#host.showPanes();
    this.move(ref, target, rules);
  }

  /** A docked view into a new group under its own (Split below), when its group has another view. */
  splitBelow(ref: ViewRef, rules: MoveRules): void {
    const place = findView(this.#host.layout.value, ref);
    if (!place || place.window || place.group.views.length < 2) return;
    this.move(ref, { kind: 'split', node: place.group.id, side: 'bottom', size: DefaultSplitSize }, rules);
  }

  /** Into the group above or below its own in its column. */
  moveInColumn(ref: ViewRef, dir: -1 | 1, rules: MoveRules): void {
    const target = moveInColumnTarget(this.#host.layout.value, ref, dir);
    if (target) this.move(ref, target, rules);
  }
}

/**
 * Where docking a view goes (`dock`, Dock right): the tabs of `into` (default its home) at its order when that group is
 * docked, else the edge its home names, else a group beside the main area on its right.
 */
export function dockTarget(
  layout: ShellLayout,
  ref: ViewRef,
  def: ShellViewDef,
  view: (id: string) => ShellViewDef | undefined,
  into?: string,
): DockTarget {
  if (into === undefined && def.home === 'band') return { kind: 'band', edge: bandEdge(def) };
  if (into === undefined && def.home === 'stage') return { kind: 'region', side: def.region?.side ?? 'right' };
  const home = into ?? (def.home && !isLayerHome(def.home) && !isShownHome(def.home) ? def.home : 'right');
  const group = findGroup(layout, home);
  if (group && !group.window) {
    const views = group.group.views.filter((v) => v !== ref);
    const order = orderOf(def);
    let index = views.length;
    for (let i = 0; i < views.length; i++) {
      if (orderOf(view(views[i])) > order) {
        index = i;
        break;
      }
    }
    return { kind: 'tab', group: group.group.id, index };
  }
  return home === 'left' || home === 'right' || home === 'bottom'
    ? { kind: 'edge', home }
    : { kind: 'split', node: 'main', side: 'right' };
}
