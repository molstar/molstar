/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bands (shell §2.1, Bands): views laid along an edge of the content, over it or pushing it, as part of the stage. A band
// is a group of one view in the main area's `bands` (`BandNode`: its edge, its mode, its kept size, whether folded), so
// it is saved with the layout and moved by the one move (`DockTarget` `band`). DOM-free; the view draws them
// (`band-view.tsx`).

import { bandNearer, bandOf, type BandMode, type BandNode, bandsOf, type ShellLayout, setBand } from './layout.js';
import type { ShellModel } from './shell-model.js';
import type { ActOptions } from './shell-types.js';
import type { ViewRef } from './layout.js';

/** How the model writes a band's change: through its one layout write, under the rules of who acts (`ActOptions`). */
export type BandWrite = (options: ActOptions | undefined, op: (l: ShellLayout) => ShellLayout) => void;

/**
 * The bands of a shell (shell §2.1, Bands), a collaborator of `ShellModel`: reads its layout and views, writes through
 * its one layout write. Placing a band is `place(ref, 'band', edge)` (`placements.ts`); what a band keeps (its mode,
 * its order at its edge, its size, its fold) is here.
 */
export class ShellBands {
  readonly #shell: ShellModel;
  readonly #write: BandWrite;

  constructor(shell: ShellModel, write: BandWrite) {
    this.#shell = shell;
    this.#write = write;
  }

  /** The bands in their stacking order (at one edge, the first nearest the edge). */
  get list(): readonly BandNode[] {
    return bandsOf(this.#shell.layout.value);
  }

  /** The band `ref` lies in, if any (shown or hidden there). */
  of(ref: ViewRef): BandNode | undefined {
    return bandOf(this.#shell.layout.value, ref);
  }

  /** Over the content or pushing it: the person's choice, else the view's (`band.mode`), else over. */
  modeOf(ref: ViewRef): BandMode {
    return this.of(ref)?.mode ?? this.#shell.view(ref)?.band?.mode ?? 'over';
  }

  /** Whether the person may change where `ref` lies (not locked, a view they may move); the app always may. */
  #mayMove(ref: ViewRef, options: ActOptions | undefined): boolean {
    return options?.by !== 'person' || this.#shell.mayMove(ref);
  }

  /** Over the content or pushing it (its menu's choice); kept with the layout. */
  setMode(ref: ViewRef, mode: BandMode, options?: ActOptions): void {
    if (!this.of(ref) || !this.#mayMove(ref, options)) return;
    this.#write(options, (l) => setBand(l, ref, { mode }));
  }

  /** One step nearer its edge (before the band before it there); nothing when it is the nearest. */
  nearer(ref: ViewRef, options?: ActOptions): void {
    if (!this.of(ref) || !this.#mayMove(ref, options)) return;
    this.#write(options, (l) => bandNearer(l, ref));
  }
}
