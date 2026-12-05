/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, type State } from '@molstar/core/reactive';
import {
  allGroups,
  defaultLayout,
  removeView,
  setRail,
  type ShellLayout,
  unfoldStranded,
  validateLayout,
} from './layout.js';
import type { RegionSizing } from './region-sizing.js';
import { type PlacementHost, placeMissing } from './view-placement.js';
import type { ShellViewDef } from './shell-types.js';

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

/**
 * The layout as a value (shell §2, Persistence), a collaborator of `ShellModel`: `save` hands it out, `restore` takes a
 * stored one back, `apply` writes a whole one (a restore, an undo), `reset` writes the default.
 */
export class LayoutStore {
  readonly #host: LayoutStoreHost;
  readonly #default: ShellLayout = defaultLayout();

  constructor(host: LayoutStoreHost) {
    this.#host = host;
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

  /** The default layout: every view at its home, nothing hidden, windows closed, the rail shown. */
  reset(): void {
    const h = this.#host;
    batch(() => {
      h.forgetSession();
      h.sizing.reset();
      const l = placeMissing(h.placement, this.#default, h.views());
      h.setLayout(h.embedded() ? setRail(l, false) : l);
    });
  }
}
