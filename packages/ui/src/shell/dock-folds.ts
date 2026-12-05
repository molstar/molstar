/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Folded parts during a drag (shell §3.10, docking L4 Folded parts): a drag held over a folded header, or over the rail
// while its group is folded, for `DockHoverMs` unfolds it so its groups take drops, and folds it again when the pointer
// leaves it without dropping. The one place a part opens without a press (docking Tensions): the app's call, no undo
// step of its own. The frame's check is allocation-free.

import { DomHost } from '../dom/index.js';
import type { DockBoxes } from './dock-targets.js';
import { findGroup, type Rect, railGroup } from './layout.js';
import type { ShellModel } from './shell-model.js';

/** How long a drag rests on a folded part before it unfolds (ms; docking Defaults). */
export const DockHoverMs = 500;

const inside = (r: Rect | undefined, x: number, y: number) =>
  !!r && x >= r.x && x < r.x + r.width && y >= r.y && y < r.y + r.height;

/** The folded parts of one drag at a time: which unfold under the pointer, and folding them back. */
export class DockFolds {
  readonly #shell: ShellModel;
  /** The layout changed under the drag (a part unfolded or folded): its boxes and targets read again. */
  readonly #changed: () => void;
  /** The folded parts on screen now: a group's id and where the pointer rests on it. */
  #folded: { readonly id: string; readonly box: Rect }[] = [];
  /** The parts this drag unfolded, and their place now. */
  #opened: { readonly id: string; box?: Rect; rail?: Rect }[] = [];
  #hover: string | undefined;
  #timer: unknown;

  constructor(shell: ShellModel, changed: () => void) {
    this.#shell = shell;
    this.#changed = changed;
  }

  /** The parts read from the boxes (at the drag's start, and after each change). */
  read(boxes: DockBoxes): void {
    const l = this.#shell.layout.value;
    const rail = railGroup(l);
    this.#folded = [];
    for (const g of boxes.groups)
      if (findGroup(l, g.id)?.group.fold && g.id !== rail?.id) this.#folded.push({ id: g.id, box: g.box });
    // The rail's group folded: the rail itself is where it unfolds.
    if (rail?.fold && boxes.rail) this.#folded.push({ id: rail.id, box: boxes.rail.box });
    for (const o of this.#opened) {
      o.box = boxes.groups.find((g) => g.id === o.id)?.box;
      o.rail = o.id === rail?.id ? boxes.rail?.box : undefined;
    }
  }

  /** The pointer at (x, y): a part left folds again; a folded part rested on unfolds after `DockHoverMs`. */
  frame(x: number, y: number): void {
    for (let i = 0; i < this.#opened.length; i++) {
      const o = this.#opened[i];
      if (inside(o.box, x, y) || inside(o.rail, x, y)) continue;
      this.#opened.splice(i, 1);
      this.#shell.collapse(o.id, true);
      this.#changed();
      return;
    }
    let over: string | undefined;
    for (let i = 0; i < this.#folded.length; i++) if (inside(this.#folded[i].box, x, y)) over = this.#folded[i].id;
    if (over === this.#hover) return;
    this.#stop();
    this.#hover = over;
    if (over !== undefined) this.#timer = DomHost.setTimeout(() => this.#unfold(over), DockHoverMs);
  }

  #unfold(id: string): void {
    this.#timer = undefined;
    this.#hover = undefined;
    if (!findGroup(this.#shell.layout.value, id)?.group.fold) return;
    this.#opened.push({ id });
    this.#shell.collapse(id, false);
    this.#changed();
  }

  #stop(): void {
    if (this.#timer !== undefined) DomHost.clearTimeout(this.#timer);
    this.#timer = undefined;
    this.#hover = undefined;
  }

  /** The drag is over: what it unfolded folds again, but `keep` (the group a drop goes into). */
  end(keep?: string): void {
    this.#stop();
    const opened = this.#opened;
    this.#opened = [];
    this.#folded = [];
    for (const o of opened) if (o.id !== keep) this.#shell.collapse(o.id, true);
  }
}
