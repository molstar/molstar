/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Folded parts during a drag (shell §3.10, docking L4 Folded parts): a drag held for `DockHoverMs` over a folded part
// (a folded header, the left edge strip, the folded bottom's button, the rail while its group is folded) unfolds it so
// its groups take drops, and folds it again when the pointer leaves it without dropping. The one place a part opens
// without a press (docking Tensions), for a while: a hold (shell §2), so a drag left or cancelled leaves all as it was,
// whoever folded the part (another hold too), with no undo step. The frame's check is allocation-free.

import { DomHost } from '../dom/index.js';
import type { DockBoxes } from './dock-targets.js';
import { foldPlace, foldsContainer, isFolded, unfoldGroup } from './folds.js';
import { findGroup, type Rect, railGroup } from './layout.js';
import type { LayoutHold, ShellModel } from './shell-model.js';

/** A drop into a part is the person's, and opens it for good. */
const P = { by: 'person' } as const;

/** How long a drag rests on a folded part before it unfolds (ms; docking Defaults). */
export const DockHoverMs = 500;

const inside = (r: Rect | undefined, x: number, y: number) =>
  !!r && x >= r.x && x < r.x + r.width && y >= r.y && y < r.y + r.height;

/**
 * A part the drag unfolded: the group hovered, the groups whose folds were found (its own, its column's head), where it
 * unfolded from and where it is now.
 */
interface Opened {
  readonly id: string;
  readonly found: readonly string[];
  readonly hold: LayoutHold;
  readonly at: Rect;
  box?: Rect;
}

/** The folded parts of one drag at a time: which unfold under the pointer, and folding them back. */
export class DockFolds {
  readonly #shell: ShellModel;
  /** The layout changed under the drag (a part unfolded or folded): its boxes and targets read again. */
  readonly #changed: () => void;
  /** The folded parts on screen now: a group's id and where the pointer rests on it. */
  #folded: { readonly id: string; readonly box: Rect }[] = [];
  /** The parts this drag unfolded, and their place now. */
  #opened: Opened[] = [];
  #hover: { readonly id: string; readonly box: Rect } | undefined;
  #timer: unknown;
  constructor(shell: ShellModel, changed: () => void) {
    this.#shell = shell;
    this.#changed = changed;
  }

  /** The parts read from the boxes (at the drag's start, and after each change). */
  read(boxes: DockBoxes): void {
    const l = this.#shell.layout.value;
    // (without the rail its group is as any other: folded to its header, or to the right edge's strip)
    const rail = this.#shell.hasPart('rail') ? railGroup(l) : undefined;
    this.#folded = [];
    // A folded header (a lower group of an edge container, a group the person folded to its header).
    for (const g of boxes.groups) if (g.id !== rail?.id && isFolded(l, g.id)) this.#folded.push(g);
    // The rail's group folded: the rail itself is where it unfolds.
    if (rail?.fold && boxes.rail) this.#folded.push({ id: rail.id, box: boxes.rail.box });
    // The edge strips' groups, the bottom's button.
    if (boxes.folds) for (const f of boxes.folds) if (isFolded(l, f.id)) this.#folded.push(f);
    for (const o of this.#opened) o.box = this.#region(boxes, o);
  }

  /** Where an unfolded part is: its edge container when it unfolded with its column (its head), else its own box. */
  #region(boxes: DockBoxes, o: Opened): Rect | undefined {
    const place = foldPlace(this.#shell.layout.value, o.id);
    const home = place?.home;
    const head = place?.head?.id;
    if (home && head && o.found.includes(head)) return boxes.edges?.[home];
    return boxes.groups.find((g) => g.id === o.id)?.box;
  }

  /** The pointer at (x, y): a part left folds again; a folded part rested on unfolds after `DockHoverMs`. */
  frame(x: number, y: number): void {
    for (let i = 0; i < this.#opened.length; i++) {
      const o = this.#opened[i];
      if (inside(o.box, x, y) || inside(o.at, x, y)) continue;
      this.#opened.splice(i, 1);
      o.hold.release();
      this.#changed();
      return;
    }
    let over: { readonly id: string; readonly box: Rect } | undefined;
    for (let i = 0; i < this.#folded.length; i++) if (inside(this.#folded[i].box, x, y)) over = this.#folded[i];
    if (over?.id === this.#hover?.id) return;
    this.#stop();
    this.#hover = over;
    if (over !== undefined) {
      const o = over;
      this.#timer = DomHost.setTimeout(() => this.#unfold(o.id, o.box), DockHoverMs);
    }
  }

  #unfold(id: string, at: Rect): void {
    this.#timer = undefined;
    this.#hover = undefined;
    const l = this.#shell.layout.value;
    const g = findGroup(l, id)?.group;
    if (!g || !isFolded(l, id)) return;
    const found: string[] = [];
    if (g.fold) found.push(id);
    const place = foldPlace(l, id);
    const head = place?.head;
    if (place && head?.fold && head.id !== id && foldsContainer(head, place.home)) found.push(head.id);
    const hold = this.#shell.hold(`drag:${id}`, (x) => unfoldGroup(x, id));
    this.#opened.push({ id, found, at, hold });
    this.#changed();
  }

  #stop(): void {
    if (this.#timer !== undefined) DomHost.clearTimeout(this.#timer);
    this.#timer = undefined;
    this.#hover = undefined;
  }

  /**
   * The drag is over: what it unfolded folds again. `drop`, the move, first: the part it goes into (`into`) stays open,
   * the person's from then on, in the one step of the drop.
   */
  end(drop?: () => void, into?: string): void {
    this.#stop();
    const opened = this.#opened;
    this.#opened = [];
    this.#folded = [];
    try {
      if (drop)
        this.#shell.act(P, () => {
          for (const o of opened) if (this.#keeps(o, into)) this.#shell.unfold(o.id, undefined, P);
          drop();
        });
    } finally {
      for (const o of opened) o.hold.release();
    }
  }

  /** Whether a drop into `into` goes into a part: its group, or one of the column it opened. */
  #keeps(o: Opened, into: string | undefined): boolean {
    if (into === undefined) return false;
    const head = foldPlace(this.#shell.layout.value, into)?.head?.id;
    return o.id === into || o.found.some((f) => f === into || f === head);
  }
}
