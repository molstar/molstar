/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Views placed on the stage (shell §2.1, Placements): one operation, `place(ref, placement, side?)`, over the region's
// own operations: `beside` a split beside the content, `replace` the maximize of the view's pane, `over` the view over
// the content (a session state of the model, like the maximize: never a place in the layout, never a drop target),
// `band` a band along an edge (shell §2.1, Bands: `side` its edge), `off` its close. DOM-free; the view draws the `over`
// view, the dim and the motion (`region-view.tsx`).

import { batch, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { EscapeRung } from '../commands/escape.js';
import {
  type BandMode,
  bandOf,
  containsLeaf,
  findGroup,
  findView,
  homeOf,
  inRegion,
  type LayoutNode,
  mainNode,
  type MoveRules,
  moveRefusal,
  noPart,
  type Refusal,
  type ShellLayout,
  type Side,
  type ViewRef,
} from './layout.js';
import { refusalWords } from './shell-labels.js';
import type { ShellModel } from './shell-model.js';
import type { PartModel, ShellPart } from './shell-part.js';
import {
  DefaultBandEdges,
  type GridShape,
  type ActOptions,
  isDockedHome,
  keyOf,
  regionSizeOf,
  ruledByPerson,
  type StagePlacement,
  viewIdOf,
} from './shell-types.js';

export type { StagePlacement, ViewPlacements } from './shell-types.js';

/**
 * What `place` did: moved (`changed`) or already so, or refused with the reason in the app's words; `folded`, the bands
 * the edge's cap folded to make room (shell §2.1, A cap per edge); `refusal`, why for code, where a rule of the layout or
 * a missing part refused it.
 */
export type PlaceResult =
  | { readonly ok: true; readonly changed: boolean; readonly folded?: readonly ViewRef[] }
  | { readonly ok: false; readonly reason: string; readonly refusal?: Refusal };

/** How a placement change moves the placed view (styles §7.1): a cut, a fade, a slide, or nothing. */
export type PlacementMotion = 'cut' | 'fade' | 'slide' | 'none';

/** A placement and its side (for `beside`, a band's edge; the side the view had for the others, when it had one). */
export interface Placed {
  readonly placement: StagePlacement;
  readonly side?: Side;
}

/** The last placement change: which view, from where to where, and how it moves. */
export interface PlacementMove {
  readonly ref: ViewRef;
  readonly from: Placed;
  readonly to: Placed;
  readonly motion: PlacementMotion;
}

/** The sides `beside` tries in a press's order after the view's first (shell §2.1, Where a press puts a view). */
const AllSides: readonly Side[] = ['right', 'left', 'bottom', 'top'];

/** `beside`'s share of the free rectangle (its width at the right or left, its height at the top or bottom): 40 %. */
export const BesideShare = 0.4;

/**
 * The motion between two placements (shell §2.1, styles §7.1): to or from `off` a cut, into or out of `over` a fade,
 * between `beside` and `replace` (or `beside` on another side) a slide. Under reduced motion the view makes a slide a
 * fade (`region-view.tsx`).
 */
export function motionOf(from: Placed, to: Placed): PlacementMotion {
  const sided = to.placement === 'beside' || to.placement === 'band';
  if (from.placement === to.placement && (!sided || from.side === to.side)) return 'none';
  if (from.placement === 'off' || to.placement === 'off') return 'cut';
  if (from.placement === 'over' || to.placement === 'over') return 'fade';
  if (from.placement === 'band' || to.placement === 'band') return 'fade';
  return 'slide';
}

/** The side of the content a region group lies on: the first split on the way to the content where they part. */
export function sideOf(l: ShellLayout, group: string): Side | undefined {
  let n: LayoutNode | undefined = mainNode(l).root;
  while (n?.kind === 'split') {
    const at = n.children.findIndex((c) => containsLeaf(c, 'content'));
    const g = n.children.findIndex((c) => holdsGroup(c, group));
    if (at < 0 || g < 0) return undefined;
    if (g !== at) return n.dir === 'row' ? (g < at ? 'left' : 'right') : g < at ? 'top' : 'bottom';
    n = n.children[at];
  }
  return undefined;
}

/**
 * The `over` placement's rung (shell §4, the Escape ladder): active while a view is over the content (or in its place,
 * keeping its chrome: shell §2.1, A replace that keeps the content's chrome); it places it off.
 * Heard with the focus on nothing too (`unfocused`). The shell's own ladder runs it first; an app with a ladder of its
 * own places it in its order.
 */
export function overRung(shell: ShellModel): EscapeRung {
  return {
    id: 'over',
    unfocused: true,
    active: () => !!shell.placements.over.value || !!shell.placements.inPlace.value,
    run: () => shell.placements.escape(),
  };
}

/** A reason as it is now: a plain value, or a state's (or a state holder's) value; a bare stream reads as none. */
function reasonNow(r: unknown): string | undefined {
  if (typeof r === 'string') return r || undefined;
  if (!r || typeof r !== 'object') return undefined;
  const state = 'asReadonly' in r ? (r as { asReadonly: unknown }).asReadonly : r;
  const v = state && typeof state === 'object' && 'value' in state ? (state as { value: unknown }).value : undefined;
  return typeof v === 'string' && v ? v : undefined;
}

function holdsGroup(n: LayoutNode, id: string): boolean {
  if (n.kind === 'group') return n.id === id;
  return n.kind === 'split' && n.children.some((c) => holdsGroup(c, id));
}

/**
 * The views placed on the stage (shell §2.1), a collaborator of `ShellModel`: reads the model's public states and
 * writes through its operations (`move`, `close`, `maximize`, `resize`), under the rules of who places (the person's
 * or the app's, docking L1). At most one `over` and one `replace`: a new one ends the one before.
 */
export class StagePlacements {
  readonly #shell: ShellModel;
  readonly #over = new State<ViewRef | undefined>(undefined);
  // A replace that keeps the content's chrome (shell §2.1)
  readonly #inPlace = new State<ViewRef | undefined>(undefined);
  /** The in-place view when placing it hid it where it was (`saved` writes it shown there). */
  #hidInPlace: ViewRef | undefined;
  readonly #moved = new State<PlacementMove | undefined>(undefined);
  /** Each view's last placement that was not `off` (a toggle brings it back). */
  readonly #last = new Map<ViewRef, Placed>();
  /** A band left for a `replace` (shell §2.1, Bands): what it returns to when the replace ends off, or laid again. */
  readonly #bands = new Map<ViewRef, { readonly edge: Side; readonly mode?: BandMode; readonly size?: number }>();
  /** The `over` view when placing it hid it where it was (`saved` writes it shown there). */
  #hid: ViewRef | undefined;
  /** The docked group each view left for a placement (shell §2.1, A docked home: its way back). */
  readonly #homes = new Map<ViewRef, { readonly group: string; readonly edge?: string }>();
  /** A `beside` asked before the main area was measured: its share taken again at the first size. */
  #pending: { readonly ref: ViewRef; readonly side: Side } | undefined;
  /** Whether the shares given before the main area had a size were taken at its first size. */
  #sharesMeasured = false;

  readonly #forget: ((ref: ViewRef) => void) | undefined;

  /** `forget`: what the model keeps for a ref goes (its port, subject, focus), as at a layout write it leaves. */
  constructor(shell: ShellModel, forget?: (ref: ViewRef) => void) {
    this.#shell = shell;
    this.#forget = forget;
    // The `over` view placed in the layout again (shown, put back, an undo, a restore): no longer over.
    listen(shell.layout, () => {
      const l = shell.layout.value;
      const o = this.#over.value;
      if (o && findView(l, o) && !l.hidden.includes(o)) this.#setOver(undefined);
      const p = this.#inPlace.value;
      if (p && findView(l, p) && !l.hidden.includes(p)) this.#setInPlace(undefined);
    });
    // unregistered, or flagged off (`visible` false: absent, shell §2): no longer over
    const gone = () => {
      const o = this.#over.value;
      if (o && (!shell.view(o) || shell.absent.value.has(viewIdOf(o)))) this.#setOver(undefined);
      const p = this.#inPlace.value;
      if (p && (!shell.view(p) || shell.absent.value.has(viewIdOf(p)))) this.#setInPlace(undefined);
    };
    listen(shell.views, gone);
    listen(shell.absent, gone);
    listen(shell.area, () => this.#measured(shell.area.value.width));
    // a maximize ends a replace that keeps the content's chrome (at most one replace: shell §2.1)
    listen(shell.maximized, () => {
      if (shell.maximized.value && this.#inPlace.value) this.#setInPlace(undefined);
    });
  }

  /** A new `over` view, or none: the one before, in no place of the layout nor a layer, has what was kept for it go. */
  #setOver(ref: ViewRef | undefined): void {
    const prev = this.#over.value;
    this.#over.set(ref);
    this.#left(prev, ref);
  }

  /** A new in-place view (shell §2.1, A replace that keeps the content's chrome), or none, as `#setOver`. */
  #setInPlace(ref: ViewRef | undefined): void {
    const prev = this.#inPlace.value;
    this.#inPlace.set(ref);
    this.#left(prev, ref);
  }

  /** `prev` left its placement for `ref`: in no place of the layout, no layer and no placement, what was kept goes. */
  #left(prev: ViewRef | undefined, ref: ViewRef | undefined): void {
    const s = this.#shell;
    if (!prev || prev === ref || this.holds(prev) || findView(s.layout.value, prev)) return;
    if (![s.card, s.page, s.modal].some((x) => x.value?.ref === prev)) this.#forget?.(prev);
  }

  /** Whether `ref` is drawn by a placement outside the layout (over the content, or in its place). */
  holds(ref: ViewRef): boolean {
    return this.#over.value === ref || this.#inPlace.value === ref;
  }

  /**
   * The view in the content's place keeping its chrome (`placements.replaceKeeps: 'chrome'`, shell §2.1): drawn in the
   * content's share, the stage's line, bottom row and bands kept over it; the content pane not maximized. Or none.
   */
  get inPlace(): ReadonlyState<ViewRef | undefined> {
    return this.#inPlace.asReadonly;
  }

  /** The view over the content (one at a time), or none. */
  get over(): ReadonlyState<ViewRef | undefined> {
    return this.#over.asReadonly;
  }

  /**
   * The layout as saved (`ShellModel.save`): the `over` view shown in the place it was hidden in to go over, as a
   * maximized view is saved shown (a placement is not part of the layout).
   */
  saved(l: ShellLayout): ShellLayout {
    const shown = [this.#over.value, this.#inPlace.value].filter(
      (v) => v && (v === this.#hid || v === this.#hidInPlace) && l.hidden.includes(v),
    );
    return shown.length ? { ...l, hidden: l.hidden.filter((h) => !shown.includes(h)) } : l;
  }

  /** The last placement change (the view's motion follows it). */
  get moved(): ReadonlyState<PlacementMove | undefined> {
    return this.#moved.asReadonly;
  }

  /** Where `ref` is on the stage now: `over`; `replace` (its pane maximized) or `beside` (a pane of the region); `off`. */
  placementOf(ref: ViewRef): StagePlacement {
    return this.placed(ref).placement;
  }

  /** `placementOf` with its side (a region pane's side of the content). */
  placed(ref: ViewRef): Placed {
    if (this.#over.value === ref) return { placement: 'over' };
    if (this.#inPlace.value === ref) return { placement: 'replace' };
    const s = this.#shell;
    const l = s.layout.value;
    // a band (shell §2.1, Bands): at its edge while it shows (folded too: its button is in the corner stack)
    const band = bandOf(l, ref);
    if (band)
      return !l.hidden.includes(ref) && s.shows(ref) ? { placement: 'band', side: band.edge } : { placement: 'off' };
    const place = findView(l, ref);
    // on screen in its pane only: its group's active view, the group open (a background tab is off)
    const open = place && place.group.active === ref && !place.group.fold;
    if (!place || !open || place.window || !inRegion(l, place.group.id) || l.hidden.includes(ref) || !s.shows(ref)) {
      return { placement: 'off' };
    }
    const side = sideOf(l, place.group.id);
    if (!side) return { placement: 'off' };
    return { placement: s.maximized.value === ref ? 'replace' : 'beside', side };
  }

  /** The last placement of `ref` that was not `off`; its first (`firstOf`) when it had none. */
  lastOf(ref: ViewRef): Placed {
    return this.#last.get(ref) ?? this.firstOf(ref);
  }

  /**
   * The placement a press takes first (shell §2.1, A view's handle): the view's `placements.first` (a band at its first
   * edge), else `beside` at its first side.
   */
  firstOf(ref: ViewRef): Placed {
    const first = this.#shell.view(ref)?.placements?.first ?? 'beside';
    if (first === 'beside') return { placement: first, side: this.firstSide(ref) };
    return first === 'band' ? { placement: first, side: this.firstEdge(ref) } : { placement: first };
  }

  /**
   * Where a press brings `ref` from off (shell §2.1, Where a press puts a view), for the person: its last placement
   * when it is allowed now (its first, `placements.first`, before it had one), else the first it allows (its first;
   * then `beside` at its sides, its first side first; then `over`; then `replace`); every one refused, the last
   * placement's reason. Why: a press never silently does nothing.
   */
  pressTarget(ref: ViewRef): Placed | { readonly reason: string } {
    const last = this.lastOf(ref);
    return this.pressTargets(ref)[0] ?? { reason: this.refusal(ref, last.placement, last.side) ?? '' };
  }

  /** Every placement a press may take now, in its order (`pressTarget`: the first; the next when a move refuses it). */
  pressTargets(ref: ViewRef): Placed[] {
    const first = this.firstSide(ref);
    const sides = this.#shell.view(ref)?.placements?.sides ?? [first, ...AllSides.filter((x) => x !== first)];
    const last = this.lastOf(ref);
    const tries: Placed[] = [
      last,
      this.firstOf(ref),
      ...sides.map((side): Placed => ({ placement: 'beside', side })),
      { placement: 'over' },
      { placement: 'replace' },
    ];
    return tries.filter(
      (p, i) =>
        !this.refusal(ref, p.placement, p.side) &&
        tries.findIndex((q) => q.placement === p.placement && q.side === p.side) === i,
    );
  }

  /** The edge a band takes when none is given: the view's first (`placements.edges`), else the top. */
  firstEdge(ref: ViewRef): Side {
    return (this.#shell.view(ref)?.placements?.edges ?? DefaultBandEdges)[0] ?? 'top';
  }

  /** The side `beside` takes when none is given: the view's first (`placements.sides`, `region.side`), else the right. */
  firstSide(ref: ViewRef): Side {
    const def = this.#shell.view(ref);
    return def?.placements?.sides?.[0] ?? def?.region?.side ?? 'right';
  }

  /**
   * Why `ref` cannot be placed so now, in the app's words, or undefined (shell §2.1, Refusals): the view's own reason
   * (`placements.refuse`, read now), a side it does not take; for the person, the lock, a view not chosen or kept out
   * of the region (docking L1), a view they cannot remove taken off.
   */
  refusal(
    ref: ViewRef,
    placement: StagePlacement | 'home',
    side?: Side,
    by: 'person' | 'app' = 'person',
  ): string | undefined {
    const s = this.#shell;
    const def = s.view(ref);
    if (!def) return s.labels.noSuchView;
    if (placement === 'band' && !s.hasPart('bands')) return s.labels.noPart('bands');
    // its tab (shell §2.1, A docked home): a docked group's, under the rules of any move
    if (placement === 'home' && !this.#homeOf(ref)) return s.labels.noSuchPlace;
    const own = placement === 'home' ? undefined : reasonNow(def.placements?.refuse?.[placement]);
    if (own) return own;
    const sides = def.placements?.sides;
    if (placement === 'beside' && sides && !sides.includes(side ?? this.firstSide(ref))) {
      return s.labels.notAtSide(def.title, side ?? this.firstSide(ref));
    }
    // a band at an edge it may not lie at: the view's own words, else the shell's (shell §2.1, Bands)
    const edge = side ?? this.firstEdge(ref);
    if (placement === 'band' && !(def.placements?.edges ?? DefaultBandEdges).includes(edge)) {
      return reasonNow(def.placements?.offEdge) ?? s.labels.notAtEdge(def.title, edge);
    }
    const title = s.paneTitle(ref).value;
    if (placement === 'off') {
      const away = this.placementOf(ref);
      return by === 'person' && def.removable === false && away !== 'over' && away !== 'off'
        ? s.labels.cannotRemove(title)
        : undefined;
    }
    if (by === 'person' && s.locked.value) return s.labels.layoutLocked;
    if (by === 'person' && !s.mayMove(ref, true)) return s.labels.cannotMove(title);
    const moves = def.moves;
    return moves && moves !== true && moves.region === false ? s.labels.cannotMove(title) : undefined;
  }

  /** Places `ref` (shell §2.1, `ShellModel.place`), under `rules`; `home`, back in its tab (A docked home). */
  place(ref: ViewRef, placement: StagePlacement | 'home', side: Side | undefined, rules: MoveRules): PlaceResult {
    const s = this.#shell;
    const by = rules.person ? 'person' : 'app';
    // a view with a docked home: off is its way back to its tab, when the rules let it move (else a plain off)
    if (placement === 'home') {
      const no = this.refusal(ref, 'home', side, by);
      return no ? { ok: false, reason: no } : this.#home(ref, by);
    }
    if (placement === 'off' && this.homeBound(ref) && !this.refusal(ref, 'home', side, by)) return this.#home(ref, by);
    if (placement === 'band' && !s.hasPart('bands')) {
      const refusal = noPart('bands');
      return { ok: false, reason: this.#reason(refusal, ref), refusal };
    }
    // a refusal changes nothing (shell §2.1, Refusals)
    const reason = this.refusal(ref, placement, side, by);
    if (reason) return { ok: false, reason };
    // the docked group it lives in, for its way home (shell §2.1, A docked home)
    const lives = this.holds(ref) ? undefined : this.#docked(ref);
    if (lives && placement !== 'off') this.#homes.set(ref, { group: lives, edge: homeOf(s.layout.value, lives) });
    const before = this.placed(ref);
    const to: Placed =
      placement === 'beside'
        ? { placement, side: side ?? this.firstSide(ref) }
        : placement === 'band'
          ? { placement, side: side ?? this.firstEdge(ref) }
          : { placement };
    if (motionOf(before, to) === 'none') {
      // as a hold put it: what the hold gives back is as asked too (shell §2, Holds)
      if (s.unheld !== s.layout.value) {
        if (placement === 'off') s.close(ref, { by });
        else if (placement === 'beside') this.#beside(ref, to.side!, by);
        else if (placement === 'band') s.move(ref, { kind: 'band', edge: to.side! }, { by });
      }
      return { ok: true, changed: false };
    }
    const refused = batch(() => {
      switch (placement) {
        case 'off': {
          if (before.placement === 'over') {
            this.#setOver(undefined);
            return undefined;
          }
          if (this.#inPlace.value === ref) {
            this.#setInPlace(undefined);
            return undefined;
          }
          // a band left for the replace: back at its edge, its mode and kept size, hidden there
          const band = this.#bands.get(ref);
          this.#bands.delete(ref);
          if (band && before.placement === 'replace') {
            s.maximize(undefined);
            s.move(ref, { kind: 'band', edge: band.edge, size: band.size }, { by: 'app' });
            if (band.mode) s.bands.setMode(ref, band.mode);
          }
          return s.close(ref, { by });
        }
        case 'beside': {
          // Its pane maximized: shown beside again (at that side already, nothing else moves).
          if (before.placement === 'replace' && before.side === to.side) {
            s.maximize(undefined);
            return undefined;
          }
          // the move first: refused, nothing changed (over kept, the maximize too)
          const no = this.#beside(ref, to.side!, by);
          if (no) return no;
          if (before.placement === 'over') this.#setOver(undefined);
          if (this.#inPlace.value === ref) this.#setInPlace(undefined);
          else if (before.placement === 'replace') s.maximize(undefined);
          return undefined;
        }
        case 'replace': {
          // keeping the content's chrome (shell §2.1): in the content's place, not a maximize
          if (s.view(ref)?.placements?.replaceKeeps === 'chrome') return this.#keep(ref, rules);
          // the one before in place ends (at most one replace)
          if (this.#inPlace.value) this.#setInPlace(undefined);
          // At most one replace: the one before ends (closed where it is), read before this view comes in.
          const m = s.maximized.value;
          const other = m && m !== ref && this.placementOf(m) === 'replace' ? m : undefined;
          // out of a band: what it keeps, for its way back (shell §2.1, Bands)
          const band = bandOf(s.layout.value, ref);
          if (band) this.#bands.set(ref, { edge: band.edge, mode: band.mode, size: band.size });
          if (before.placement === 'off' || before.placement === 'over' || band) {
            const no = this.#beside(ref, this.#paneSide(ref) ?? this.lastBeside(ref), by);
            if (no) return no;
          }
          if (before.placement === 'over') this.#setOver(undefined);
          if (other) s.close(other);
          s.maximize(ref);
          return undefined;
        }
        case 'band': {
          // laid along its edge (shell §2.1, Bands), last in its stack: the move first, refused nothing changes
          // laid again at the edge it left for a replace: its mode and kept size back too
          const kept = this.#bands.get(ref);
          this.#bands.delete(ref);
          const back = kept?.edge === to.side ? kept : undefined;
          const no = s.move(ref, { kind: 'band', edge: to.side!, size: back?.size }, { by });
          if (no && no.refused !== 'unchanged') return no;
          if (back?.mode) s.bands.setMode(ref, back.mode);
          if (before.placement === 'over') this.#setOver(undefined);
          if (this.#inPlace.value === ref) this.#setInPlace(undefined);
          if (s.maximized.value === ref) s.maximize(undefined);
          return undefined;
        }
        case 'over': {
          const l = s.layout.value;
          const no = moveRefusal(l, [ref], { kind: 'region', side: 'right' }, rules, findView(l, ref)?.group.id);
          if (no) return no;
          // At most one over: the one before ends (it is in no place, so it is off). Over first, so the view's body
          // and what is kept for it stay through its close below.
          this.#setOver(ref);
          if (this.#inPlace.value === ref) this.#setInPlace(undefined);
          if (s.maximized.value === ref) s.maximize(undefined);
          // open in a layer (a card, a page, a modal): it leaves it, so its body is drawn once
          if ([s.card, s.page, s.modal].some((x) => x.value?.ref === ref)) s.close(ref);
          this.#hid = findView(l, ref) && !l.hidden.includes(ref) ? ref : undefined;
          if (this.#hid) s.close(ref);
          return undefined;
        }
      }
    });
    if (refused) return { ok: false, reason: this.#reason(refused, ref), refusal: refused };
    const after = this.placed(ref);
    if (after.placement !== 'off') this.#last.set(ref, after);
    this.#moved.set({ ref, from: before, to: after, motion: motionOf(before, after) });
    return { ok: true, changed: true };
  }

  /**
   * The content and `refs` as a grid's cells (`ShellModel.grid`, shell §2.1): refused, nothing changes, for a count of
   * `refs` the shape does not take (one for `2x1` and `1x2`, three for `2x2`), a view refusing beside, or a view the
   * grid would close that may not be closed; else every view of the panes beside the content not among them closed,
   * each placed beside, then the grid arranged in their order.
   */
  grid(
    refs: readonly ViewRef[],
    shape: GridShape,
    rules: MoveRules,
    arrange: (columns: number, order: readonly ViewRef[]) => void,
  ): PlaceResult {
    const s = this.#shell;
    const need = shape === '2x2' ? 3 : 1;
    if (refs.length !== need) return { ok: false, reason: s.labels.gridViews(shape, need) };
    const by = rules.person ? 'person' : 'app';
    for (const ref of refs) {
      const reason = this.refusal(ref, 'beside', undefined, by);
      if (reason) return { ok: false, reason };
    }
    const closed = this.#besideContent().filter((v) => !refs.includes(v));
    for (const ref of closed) {
      const def = s.view(ref);
      const reason =
        reasonNow(def?.placements?.refuse?.off) ??
        (by === 'person' && def?.removable === false ? s.labels.cannotRemove(s.paneTitle(ref).value) : undefined);
      if (reason) return { ok: false, reason };
    }
    return batch((): PlaceResult => {
      for (const ref of closed) s.close(ref, { by });
      for (const ref of refs) {
        const r = this.place(ref, 'beside', undefined, rules);
        if (!r.ok) return r;
      }
      arrange(shape === '1x2' ? 1 : 2, refs);
      return { ok: true, changed: true };
    });
  }

  /** Every view of the panes beside the content that is not hidden (a background tab too). */
  #besideContent(): ViewRef[] {
    const s = this.#shell;
    const l = s.layout.value;
    const out: ViewRef[] = [];
    const walk = (n: LayoutNode | undefined) => {
      if (n?.kind === 'split') for (const c of n.children) walk(c);
      else if (n?.kind === 'group') for (const v of n.views) if (!l.hidden.includes(v) && s.shows(v)) out.push(v);
    };
    walk(mainNode(l).root);
    return out;
  }

  /**
   * A replace keeping the content's chrome (shell §2.1): the view leaves its place (hidden there) for the content's;
   * the replace before ends (a maximized one closed where it is), and the view's own over or maximize.
   */
  #keep(ref: ViewRef, rules: MoveRules): Refusal | undefined {
    const s = this.#shell;
    const l = s.layout.value;
    const no = moveRefusal(l, [ref], { kind: 'region', side: 'right' }, rules, findView(l, ref)?.group.id);
    if (no) return no;
    const m = s.maximized.value;
    if (m && m !== ref && this.placementOf(m) === 'replace') {
      s.maximize(undefined);
      s.close(m);
    }
    // in place first, so the view's body and what is kept for it stay through its close below
    this.#setInPlace(ref);
    if (this.#over.value === ref) this.#setOver(undefined);
    if (s.maximized.value === ref) s.maximize(undefined);
    if ([s.card, s.page, s.modal].some((x) => x.value?.ref === ref)) s.close(ref);
    this.#hidInPlace = findView(l, ref) && !l.hidden.includes(ref) ? ref : undefined;
    if (this.#hidInPlace) s.close(ref);
    return undefined;
  }

  /**
   * Whether `ref` has a docked home it is away from (shell §2.1, A docked home): `placements.home`, and over the content,
   * in its place, or in no docked group (beside, a band, a window).
   */
  homeBound(ref: ViewRef): boolean {
    const def = this.#shell.view(ref);
    return !!def?.placements?.home && isDockedHome(def.home) && (this.holds(ref) || !this.inHomeGroup(ref));
  }

  /**
   * Whether `ref` is in the docked group it lives in (a column's, the bottom's: not a pane of the region, a band or a
   * window), its tab there shown or not (shell §2.1, A docked home: its home follows where the person put it).
   */
  inHomeGroup(ref: ViewRef): boolean {
    return this.#docked(ref) !== undefined;
  }

  /** The docked group `ref` is in now, or none. */
  #docked(ref: ViewRef): string | undefined {
    const l = this.#shell.layout.value;
    const place = findView(l, ref);
    return place && !place.window && !inRegion(l, place.group.id) && !bandOf(l, ref) ? place.group.id : undefined;
  }

  /**
   * Where `ref` goes home to (shell §2.1, A docked home): the docked group it is in now (over the content or in its
   * place, its tab is there), else the one it left for its placement (the edge it was in, that group gone), else its
   * def's `home` when that is a docked group (`into` undefined); none, no home.
   */
  #homeOf(ref: ViewRef): { readonly into?: string } | undefined {
    const now = this.#docked(ref);
    if (now) return { into: now };
    // the group it left, else the edge it was in (a group of one goes with its view)
    const left = this.#homes.get(ref);
    if (left) return { into: findGroup(this.#shell.layout.value, left.group) ? left.group : left.edge };
    return isDockedHome(this.#shell.view(ref)?.home) ? {} : undefined;
  }

  /**
   * Back in its tab (shell §2.1, A docked home): out of over or in place, its pane's maximize ended, docked into the
   * group it lives in at its `order` (`dock`), shown and active there. One act of `by`'s (one undo step for the person).
   */
  #home(ref: ViewRef, by: 'person' | 'app'): PlaceResult {
    const s = this.#shell;
    const before = this.placed(ref);
    const l = s.layout.value;
    const at = this.#homeOf(ref);
    if (!at) return { ok: false, reason: s.labels.noSuchPlace };
    if (
      !this.holds(ref) &&
      this.inHomeGroup(ref) &&
      !l.hidden.includes(ref) &&
      findView(l, ref)?.group.active === ref
    ) {
      return { ok: true, changed: false };
    }
    batch(() => {
      if (this.#over.value === ref) this.#setOver(undefined);
      if (this.#inPlace.value === ref) this.#setInPlace(undefined);
      if (s.maximized.value === ref) s.maximize(undefined);
      this.#bands.delete(ref);
      if (!this.inHomeGroup(ref)) s.dock(ref, at.into, { by });
      s.show(viewIdOf(ref), { key: keyOf(ref), by });
    });
    const after = this.placed(ref);
    this.#moved.set({ ref, from: before, to: after, motion: motionOf(before, after) });
    return { ok: true, changed: true };
  }

  /**
   * A view placed with a docked home closed (shell §2.1, A docked home): it goes home, as `off` does; whether it did (not
   * over the content nor in its place, off already, or home refused: a plain close).
   */
  closeHome(ref: ViewRef, options: ActOptions | undefined): boolean {
    const by = ruledByPerson(options) ? 'person' : 'app';
    if (!this.homeBound(ref) || this.holds(ref) || this.placementOf(ref) === 'off') return false;
    if (this.refusal(ref, 'home', undefined, by)) return false;
    this.#shell.place(ref, 'home', undefined, options);
    return true;
  }

  /**
   * Escape's rung (shell §4): the view over the content, else the one in its place keeping its chrome, placed off (the
   * person's); whether it ran.
   */
  escape(): boolean {
    const o = this.#over.value ?? this.#inPlace.value;
    if (!o) return false;
    this.#shell.place(o, 'off', undefined, { by: 'person' });
    return true;
  }

  /** The side of the last `beside` (a replace from off comes in at it). */
  lastBeside(ref: ViewRef): Side {
    return this.#last.get(ref)?.side ?? this.firstSide(ref);
  }

  /** The side of the pane `ref` is in (a background tab, hidden), when it is in a pane of the region. */
  #paneSide(ref: ViewRef): Side | undefined {
    const l = this.#shell.layout.value;
    const place = findView(l, ref);
    return place && !place.window && inRegion(l, place.group.id) ? sideOf(l, place.group.id) : undefined;
  }

  /**
   * Beside the content at `side`: in a pane at that side already (a background tab, hidden there), shown in it (its
   * group's active view, open); else moved there at 40 % of the free rectangle along it, or the view's `region.size` at that side.
   */
  #beside(ref: ViewRef, side: Side, by: 'person' | 'app'): Refusal | undefined {
    const s = this.#shell;
    if (this.#paneSide(ref) === side) {
      s.show(viewIdOf(ref), { key: keyOf(ref), by });
      return undefined;
    }
    // a size by side or by share (shell §2.1, A placed view's size by side), else 40 %
    const own = regionSizeOf(s.view(ref)?.region?.size, side, s.free.value);
    const no = s.move(ref, { kind: 'region', side, size: own ?? this.#share(side) }, { by });
    if (no?.refused === 'unchanged') return undefined;
    // asked before the main area was measured: its share again at the first size (shell §2.1)
    if (!no && own === undefined && !(s.area.value.width > 0)) this.#pending = { ref, side };
    return no;
  }

  #share(side: Side): number {
    const f = this.#shell.free.value;
    return Math.round(BesideShare * (side === 'left' || side === 'right' ? f.width : f.height));
  }

  #measured(width: number): void {
    if (!(width > 0)) return;
    const s = this.#shell;
    const p = this.#pending;
    this.#pending = undefined;
    const place = p && findView(s.layout.value, p.ref);
    if (p && place && sideOf(s.layout.value, place.group.id) === p.side) s.resize(place.group.id, this.#share(p.side));
    if (this.#sharesMeasured) return;
    this.#sharesMeasured = true;
    // a share given before the main area had a size (shell §2.1, A placed view's size by side): at its first size
    const l = s.layout.value;
    const walk = (n: LayoutNode | undefined) => {
      if (n?.kind === 'split') for (const c of n.children) walk(c);
      if (n?.kind !== 'group' || !n.active) return;
      const size = s.view(n.active)?.region?.size;
      const side = sideOf(l, n.id);
      const share = side && (typeof size === 'object' ? size[side] : size);
      if (side && typeof share === 'string') s.resize(n.id, regionSizeOf(share, side, s.free.value)!);
    };
    walk(mainNode(l).root);
  }

  #reason(r: Refusal, ref: ViewRef): string {
    const t = this.#shell.labels;
    return refusalWords(t, r, this.#shell.paneTitle(r.ref ?? ref).value) ?? t.noSuchPlace;
  }
}

/** The placements' model as the shell has it (`placements`). */
export interface PlacementsModel extends PartModel {
  readonly api: StagePlacements;
}

/** Views placed on the stage (shell §2.1, Placements) as a part (shell §2.2): `ShellModel.placements`, `place`, `grid`. */
export function placements(): ShellPart {
  return {
    id: 'placements',
    model({ shell, forget }): PlacementsModel {
      const api = new StagePlacements(shell, forget);
      return {
        api,
        saved: (l) => api.saved(l),
        draws: (ref) => api.holds(ref),
        drawn: [api.over, api.inPlace],
        close: (ref, options) => api.closeHome(ref, options),
      };
    },
  };
}
