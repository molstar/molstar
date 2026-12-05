/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, type State } from '@molstar/core/reactive';
import {
  allGroups,
  defaultLayout,
  findView,
  type Refusal,
  type MoveRules,
  removeView,
  setHidden,
  setRail,
  type ShellLayout,
  unfoldStranded,
  validateLayout,
} from './layout.js';
import type { RegionSizing } from './region-sizing.js';
import { type PlacementHost, placeMissing } from './view-placement.js';
import type { NamedLayout, ShellViewDef } from './shell-types.js';

/** What the layout's store reads of the model and does to it. */
export interface LayoutStoreHost {
  readonly layout: State<ShellLayout>;
  readonly sizing: RegionSizing;
  readonly placement: PlacementHost;
  /** Every registered view. */
  views(): readonly ShellViewDef[];
  view(ref: string): ShellViewDef | undefined;
  /** The model's one layout write. */
  setLayout(layout: ShellLayout): void;
  /** The person's undo steps forgotten (a layout from outside: they were on another one). */
  clearSteps(): void;
  /** What the session kept of the layout it leaves (window rectangles, an on-demand view's over, a maximize). */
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

/** Whether a write changed what a layout keeps (`save`'s value; the ids of nodes aside). */
const kept = (host: LayoutStoreHost) => JSON.stringify(host.sizing.persisted(host.layout.value));

/**
 * The layout as a value (shell §2, Persistence), a collaborator of `ShellModel`: `save` hands it out, `restore` takes a
 * stored one back, `apply` writes a whole one (a restore, an undo), `reset` writes the default.
 */
export class LayoutStore {
  readonly #host: LayoutStoreHost;
  readonly #default: ShellLayout;
  readonly layouts: readonly NamedLayout[];

  constructor(host: LayoutStoreHost, layouts: readonly NamedLayout[] = []) {
    this.#host = host;
    this.layouts = layouts;
    this.#default = defaultLayoutOf(layouts);
  }

  /** The layout as a value to keep: the person's sizes; views not to be remembered or on demand left out. */
  save(): ShellLayout {
    const h = this.#host;
    let l = h.sizing.persisted(h.layout.value);
    for (const ref of allGroups(l).flatMap((g) => g.views)) {
      // an on-demand view is not opened by a restore (it opens when asked): left out, placed at its home hidden
      const def = h.view(ref);
      if (def?.remember === false || def?.onDemand) l = removeView(l, ref);
    }
    return l;
  }

  /** A stored layout back (validated); false when refused. The person's steps were on another layout: forgotten. */
  restore(value: unknown): boolean {
    const l = validateLayout(value);
    if (!l) return false;
    this.#host.clearSteps();
    this.apply(l);
    return true;
  }

  /** A whole layout value written (`restore`, an undo): the registered views it lacks at their homes, sizes clamped. */
  readonly apply = (l: ShellLayout): void => {
    const h = this.#host;
    h.sizing.reset();
    h.setLayout(h.sizing.clampSizes(unfoldStranded(placeMissing(h.placement, l, h.views()))));
  };

  /**
   * A named layout written (`ShellOptions.layouts`), placed as a restore places a layout, the undo kept; why not when it
   * is refused (the person's under the lock, an id not there, the layout already so).
   */
  applyLayout(id: string, rules: MoveRules): Refusal | undefined {
    if (rules.locked) return { refused: 'layoutLocked' };
    const l = validateLayout(this.layouts.find((x) => x.id === id)?.layout);
    if (!l) return { refused: 'nowhere' };
    const before = this.#host.layout.value;
    const was = kept(this.#host);
    this.apply(l);
    if (kept(this.#host) !== was) return undefined;
    this.#host.setLayout(before);
    return { refused: 'unchanged' };
  }

  /**
   * The default layout written (`layouts[0]`, else the shell's): every registered view at its place in it (the ones it
   * lacks, late ones included, at their homes), nothing hidden but the on-demand views, no window, the rail shown. The
   * person's is refused while locked, a reset of a layout already so is `unchanged`.
   */
  reset(rules: MoveRules): Refusal | undefined {
    if (rules.locked) return { refused: 'layoutLocked' };
    const h = this.#host;
    const before = h.layout.value;
    const was = kept(h);
    batch(() => {
      h.forgetSession();
      h.sizing.reset();
      const views = h.views();
      let l = placeMissing(h.placement, resetBase(this.#default), views);
      for (const d of views) if (d.onDemand && findView(l, d.id)) l = setHidden(l, d.id, true);
      h.setLayout(h.embedded() ? setRail(l, false) : l);
    });
    if (kept(h) !== was) return undefined;
    h.setLayout(before);
    return { refused: 'unchanged' };
  }
}
