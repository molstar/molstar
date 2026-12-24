/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, type State } from '@molstar/core/reactive';
import { deepEqual } from '@molstar/core/util/object';
import {
  allGroups,
  defaultLayout,
  type DockTarget,
  findGroup,
  findView,
  inRightColumn,
  selectView,
  type ViewRef,
  type Refusal,
  type MoveRules,
  RightGroup,
  removeView,
  setHidden,
  setRail,
  type ShellLayout,
  validateLayout,
} from './layout.js';
import { unfoldColumn } from './folds.js';
import type { LayoutAside } from './layout-aside.js';
import type { HeldClaims, Holds } from './holds.js';
import type { RegionSizing } from './region-sizing.js';
import type { LayoutWrite } from './shell-moves.js';
import { type PlacementHost, placeMissing } from './view-placement.js';
import { remembered, withPlaces } from './view-places.js';
import { isLayerHome, isShownHome, type NamedLayout, type ShellViewDef } from './shell-types.js';

/** What the layout's store reads of the model and does to it. */
export interface LayoutStoreHost {
  readonly layout: State<ShellLayout>;
  readonly sizing: RegionSizing;
  /** What holds have of the layout (shell §2, Holds): let go of by a layout chosen whole, kept over a restore. */
  readonly holds: Holds;
  readonly placement: PlacementHost;
  /** Every registered view. */
  views(): readonly ShellViewDef[];
  view(ref: string): ShellViewDef | undefined;
  /** The model's one layout write (`reveal`: the view moved, shown where it lands). */
  setLayout(layout: ShellLayout, reveal?: ViewRef): void;
  /** The model's write of an operation (`LayoutWrite`). */
  readonly write: LayoutWrite;
  /** A whole layout from elsewhere written, what holds have of it put over it (`Holds.over`), the sizes clamped then. */
  setWhole(layout: ShellLayout): void;
  /** `ShellMoves.move`, and `dock` (into the view's home). */
  move(ref: ViewRef, target: DockTarget, rules: MoveRules): Refusal | undefined;
  dock(ref: ViewRef, rules: MoveRules): void;
  /** The person's undo steps forgotten (a layout from outside: they were on another one). */
  clearSteps(): void;
  /** What a stored layout has of a part the shell is without (shell §2.2). */
  readonly aside: LayoutAside;
  /** What the session kept of the layout it leaves (an on-demand view's over, a maximize). */
  forgetSession(): void;
  /** Embedded keeps its rail hidden (the host page drives it). */
  embedded(): boolean;
}

/** The layout a shell starts from and a reset returns to: the first named one (when it is a valid layout), else the shell's. */
export function defaultLayoutOf(layouts: readonly NamedLayout[] | undefined): ShellLayout {
  return validateLayout(layouts?.[0]?.layout) ?? defaultLayout();
}

/** A default layout as a reset starts from it: its windows closed, nothing hidden (their views go home). */
const resetBase = (l: ShellLayout): ShellLayout => ({ ...l, windows: [], hidden: [] });

/** What there was before a layout chosen whole: shown, kept, held. */
interface Chosen {
  readonly layout: ShellLayout;
  readonly was: ShellLayout;
  readonly held: HeldClaims | undefined;
}

/** What a layout keeps (`save`'s value before the views that are not remembered go). */
const kept = (host: LayoutStoreHost) => host.aside.joined(host.sizing.persisted(host.layout.value));

/**
 * The layout as a value (shell §2, Persistence), a collaborator of `ShellModel`: `save` hands it out, `restore` takes a
 * stored one back, `apply` writes a whole one (a restore, an undo), `reset` writes the default.
 */
export class LayoutStore {
  readonly #host: LayoutStoreHost;
  readonly #default: ShellLayout;
  readonly layouts: readonly NamedLayout[];
  // the named layout the layout is: the one written last, until the person edits it (`edited`); the app's writes keep it
  #current: string | undefined;
  // the person's own apply or reset is in flight: the step that records it is not an edit of it
  #own = false;

  constructor(host: LayoutStoreHost, layouts: readonly NamedLayout[] = [], current?: string) {
    this.#host = host;
    this.layouts = layouts;
    this.#current = current;
    this.#default = defaultLayoutOf(layouts);
  }

  /** The layout as an undo step keeps it: the person's sizes, nothing held, what is aside in it. */
  readonly kept = (): ShellLayout => kept(this.#host);

  /**
   * The layout as a value to keep: the person's sizes; views not to be remembered or on demand left out, where these and
   * the windows' views are remembered (`places`); what the shell has no part for as it was stored (`LayoutAside`). The
   * parts add theirs (`PartModel.saved`).
   */
  save(): ShellLayout {
    const h = this.#host;
    let l = kept(h);
    for (const ref of allGroups(l).flatMap((g) => g.views)) {
      // an on-demand view is not opened by a restore (it opens when asked): left out, placed at its home hidden
      const def = h.view(ref);
      const at = l;
      if (def?.remember === false || def?.onDemand) l = removeView(l, ref);
      if (def?.remember !== false) l = remembered(l, ref, at);
    }
    return l;
  }

  /** A stored layout back (validated); false when refused. The person's steps were on another layout: forgotten. */
  restore(value: unknown): boolean {
    const l = validateLayout(value);
    if (!l) return false;
    this.#host.clearSteps();
    this.apply(l);
    this.#current = undefined;
    return true;
  }

  /** A whole layout value written (`restore`, an undo): the registered views it lacks at their homes, sizes clamped. */
  readonly apply = (l: ShellLayout): void => {
    const h = this.#host;
    h.sizing.reset();
    const from = h.aside.take(l);
    h.setWhole(h.aside.closed(placeMissing(h.placement, from, h.views()), from));
  };

  /** The named layout the layout is now (shell §2, Layouts): the one applied last (or the default's at the start, after a reset), until the person edits it. */
  current(): string | undefined {
    return this.#current;
  }

  /** The person's act or gesture changed the layout: no named layout is current (but the person's own apply or reset). */
  edited(): void {
    if (this.#own) this.#own = false;
    else this.#current = undefined;
  }

  /**
   * A named layout written (`ShellOptions.layouts`), placed as a restore places a layout, the undo kept; why not when it
   * is refused (the person's under the lock, an id not there, the layout already so).
   */
  applyLayout(id: string, rules: MoveRules): Refusal | undefined {
    if (rules.locked) return { refused: 'layoutLocked' };
    const l = validateLayout(this.layouts.find((x) => x.id === id)?.layout);
    if (!l) return { refused: 'nowhere' };
    const back = this.#chosen();
    // its own places win, the others stay (only a reset forgets them)
    this.apply(withPlaces(l, { ...back.was.places, ...l.places }));
    this.#current = id;
    return this.#unchanged(back, rules);
  }

  /**
   * A layout is chosen whole: the holds let go of what they changed (shell §2, Holds: it is the chooser's now). What
   * comes back when nothing of it changes (`#unchanged`).
   */
  #chosen(): Chosen {
    const { holds, layout } = this.#host;
    const back = { layout: layout.value, was: kept(this.#host), held: holds.claimed() };
    holds.forget();
    return back;
  }

  /** Whether the chosen layout is the one there was, shown and kept: refused, as if never written. */
  #unchanged(back: Chosen, rules: MoveRules): Refusal | undefined {
    const h = this.#host;
    // what holds had shown otherwise is a change to who looks at it
    const shown = !!back.held && !deepEqual(h.layout.value, back.layout);
    const changed = !deepEqual(kept(h), back.was);
    // the step that records it is no edit of it (none is recorded when what is kept is the same)
    if (changed) this.#own = !!rules.person;
    if (changed || shown) return undefined;
    h.holds.recall(back.held);
    h.setLayout(back.layout);
    return { refused: 'unchanged' };
  }

  /** The group a view is at home in: its group in the default layout, else its def's docked home (none: it has no place). */
  #homeOf(ref: ViewRef): string | undefined {
    const placed = findView(resetBase(this.#default), ref)?.group.id;
    const def = this.#host.view(ref);
    if (placed || !def || def.instances === 'many') return placed;
    return isLayerHome(def.home) || isShownHome(def.home) ? undefined : (def.home ?? RightGroup);
  }

  /** Whether a view is at its place in the default layout: shown, in its group there (a view with no place is). */
  atHome(ref: ViewRef): boolean {
    return this.#atHomeIn(this.#host.layout.value, ref);
  }

  #atHomeIn(l: ShellLayout, ref: ViewRef): boolean {
    const home = this.#homeOf(ref);
    const now = findView(l, ref);
    return home === undefined || (!!now && !now.window && now.group.id === home && !l.hidden.includes(ref));
  }

  /**
   * A view back at its place in the default layout, shown, the rest kept: into its group there when that group is in
   * the layout, else to its def's home. Refused: under the lock, for a view the person may not move, when it is at home.
   */
  resetLocation(ref: ViewRef, rules: MoveRules): Refusal | undefined {
    const h = this.#host;
    if (rules.locked) return { refused: 'layoutLocked' };
    if (!h.view(ref)) return { refused: 'nowhere' };
    if (rules.chosen && !rules.chosen(ref)) return { refused: 'cannotMove', ref };
    // there because a hold brought it: it is what the hold gives back that goes home
    if (this.atHome(ref) && this.#atHomeIn(h.holds.given(h.layout.value), ref)) return { refused: 'unchanged' };
    const before = h.layout.value;
    const home = this.#homeOf(ref)!;
    const group = findGroup(before, home);
    const index = findView(resetBase(this.#default), ref)?.group.views.indexOf(ref) ?? -1;
    if (group && !group.window && index >= 0) {
      const refused = h.move(
        ref,
        { kind: 'tab', group: home, index: Math.min(index, group.group.views.length) },
        rules,
      );
      if (refused && refused.refused !== 'unchanged') return refused;
    } else h.dock(ref, rules);
    const placed = findView(h.layout.value, ref);
    if (!placed || (h.layout.value === before && placed.group.id !== home)) return { refused: 'cannotMove', ref };
    // its group opens, and the column it is under when that is folded (as `show` does: shell §2, Folds)
    h.write((from) => {
      const at = findView(from, ref);
      if (!at) return from;
      const l = unfoldColumn(selectView(from, ref), at.group.id);
      // shown in the right column while the rail is hidden: the rail comes back (as `show` does)
      return !l.rail && !at.window && inRightColumn(l, at.group.id) ? setRail(l, true) : l;
    }, ref);
    return undefined;
  }

  /**
   * The default layout written (`layouts[0]`, else the shell's): every registered view at its place in it (the ones it
   * lacks, late ones included, at their homes), nothing hidden but the on-demand views, no window, the rail shown. The
   * person's is refused while locked, a reset of a layout already so is `unchanged`.
   */
  reset(rules: MoveRules): Refusal | undefined {
    if (rules.locked) return { refused: 'layoutLocked' };
    const h = this.#host;
    const back = this.#chosen();
    batch(() => {
      h.forgetSession();
      h.sizing.reset();
      const views = h.views();
      const from = h.aside.take(resetBase(this.#default));
      let l = h.aside.closed(placeMissing(h.placement, from, views), from);
      for (const d of views) if (d.onDemand && findView(l, d.id)) l = setHidden(l, d.id, true);
      h.setLayout(h.embedded() ? setRail(l, false) : l);
    });
    this.#current = this.layouts[0]?.id;
    return this.#unchanged(back, rules);
  }
}
