/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Folded parts during a drag (shell §3.10, docking L4 Folded parts): a drag held for `DockHoverMs` over a folded part
// (a folded header, the left edge strip, the folded bottom's button, the rail while its group is folded) unfolds it so
// its groups take drops, and when the pointer leaves it without dropping folds it again as it found it: the same fold
// on the same group, the person's or the part's (`folds.ts`). The one place a part opens without a press (docking
// Tensions): the person's drag, no undo step of its own. The frame's check is allocation-free.

import { DomHost } from '../dom/index.js';
import type { DockBoxes } from './dock-targets.js';
import { foldPlace, foldsContainer, isFolded } from './folds.js';
import { findGroup, type GroupFold, type Rect, railGroup } from './layout.js';
import type { ShellModel } from './shell-model.js';

/** The drag is the person's: what it unfolds and folds back is part of its one step (`DockFolds.commit`). */
const P = { by: 'person' } as const;

/** How long a drag rests on a folded part before it unfolds (ms; docking Defaults). */
export const DockHoverMs = 500;

const inside = (r: Rect | undefined, x: number, y: number) =>
  !!r && x >= r.x && x < r.x + r.width && y >= r.y && y < r.y + r.height;

/** A fold a hover found: on which group (the hovered one, or the head of its column), and whose it was. */
interface Found {
  readonly id: string;
  readonly by: GroupFold['by'];
}

/** A part the drag unfolded: the group hovered, the folds it had, where it unfolded from and where it is now. */
interface Opened {
  readonly id: string;
  readonly found: readonly Found[];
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
  /**
   * The person's step opened at the first unfold (`layoutStep`): a drop into the part is one step with it, so its undo
   * puts the fold back too; folded back with no drop, the step changes nothing and records none.
   */
  #step: (() => void) | undefined;

  constructor(shell: ShellModel, changed: () => void) {
    this.#shell = shell;
    this.#changed = changed;
  }

  /** The parts read from the boxes (at the drag's start, and after each change). */
  read(boxes: DockBoxes): void {
    const l = this.#shell.layout.value;
    const rail = railGroup(l);
    this.#folded = [];
    // A folded header (a lower group of an edge container, a group the person folded to its header).
    for (const g of boxes.groups) if (g.id !== rail?.id && isFolded(l, g.id)) this.#folded.push(g);
    // The rail's group folded: the rail itself is where it unfolds.
    if (rail?.fold && boxes.rail) this.#folded.push({ id: rail.id, box: boxes.rail.box });
    // The left edge strip's groups, the bottom's button.
    if (boxes.folds) for (const f of boxes.folds) if (isFolded(l, f.id)) this.#folded.push(f);
    for (const o of this.#opened) o.box = this.#region(boxes, o);
  }

  /** Where an unfolded part is: its edge container when it unfolded with its column (its head), else its own box. */
  #region(boxes: DockBoxes, o: Opened): Rect | undefined {
    const place = foldPlace(this.#shell.layout.value, o.id);
    const home = place?.home;
    const head = place?.head?.id;
    if (home && head && o.found.some((f) => f.id === head)) return boxes.edges?.[home];
    return boxes.groups.find((g) => g.id === o.id)?.box;
  }

  /** The pointer at (x, y): a part left folds again; a folded part rested on unfolds after `DockHoverMs`. */
  frame(x: number, y: number): void {
    for (let i = 0; i < this.#opened.length; i++) {
      const o = this.#opened[i];
      if (inside(o.box, x, y) || inside(o.at, x, y)) continue;
      this.#opened.splice(i, 1);
      this.#refold(o);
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
    // The folds found, the group's own first: folding back in this order puts both back (a group under a folded head
    // counts as folded, and the person's fold folds only an open one).
    const found: Found[] = [];
    if (g.fold) found.push({ id, by: g.fold.by });
    const place = foldPlace(l, id);
    const head = place?.head;
    if (place && head?.fold && head.id !== id && foldsContainer(head, place.home))
      found.push({ id: head.id, by: head.fold.by });
    this.#opened.push({ id, found, at });
    this.#step ??= this.#shell.layoutStep();
    this.#shell.unfold(id, undefined, P);
    this.#changed();
  }

  /** The folds a part had, back: the person's as the person's, the part's as the part's; the shell's is its rule's. */
  #refold(o: Opened): void {
    for (const f of o.found) {
      if (f.by === 'part') this.#shell.rest(f.id, P);
      else if (f.by === 'person') this.#shell.fold(f.id, P);
    }
  }

  #stop(): void {
    if (this.#timer !== undefined) DomHost.clearTimeout(this.#timer);
    this.#timer = undefined;
    this.#hover = undefined;
  }

  /** After the drop's move (or none): the step opened at the first unfold closed, the move in it. */
  commit(): void {
    const step = this.#step;
    this.#step = undefined;
    step?.();
  }

  /** The drag is over: what it unfolded folds again, but where `keep` is (the group a drop goes into). */
  end(keep?: string): void {
    this.#stop();
    const opened = this.#opened;
    this.#opened = [];
    this.#folded = [];
    const l = this.#shell.layout.value;
    const keepHead = keep === undefined ? undefined : foldPlace(l, keep)?.head?.id;
    for (const o of opened) {
      const kept = keep !== undefined && (o.id === keep || o.found.some((f) => f.id === keep || f.id === keepHead));
      if (!kept) this.#refold(o);
    }
  }
}
