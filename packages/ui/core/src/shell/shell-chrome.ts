/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ShellMode } from './shell-types.js';

/**
 * The frame's chrome (shell §2, §3.9), a collaborator of `ShellModel`: expanded and fullscreen; the shell's width, the
 * main area's size and the mode (compact only where a part draws it, `PartView.compact`).
 */
export class ShellChrome {
  readonly widthState = new State(0);
  readonly areaState = new State({ width: 0, height: 0 });
  /** The page runs right to left: the docked tree is laid from its right end. */
  readonly rtlState = new State(false);
  readonly modeOptionState: State<'auto' | ShellMode>;
  readonly modeState: ReadonlyState<ShellMode>;
  /** Expanded (shell §3.9): the shell's chrome away, the main area takes the shell. */
  readonly expandedState = new State(false);
  readonly #fullscreen = new State(false);
  readonly #fullscreenRequest = new State<boolean | undefined>(undefined);
  readonly #fullscreenAvailable: State<true | string>;

  constructor(modeOption: 'auto' | ShellMode, compactWidth: number, fullscreenUnavailable: string, compact: boolean) {
    this.#fullscreenAvailable = new State<true | string>(fullscreenUnavailable);
    this.modeOptionState = new State<'auto' | ShellMode>(modeOption);
    this.modeState = derive([this.widthState, this.modeOptionState], (w, m) =>
      m !== 'auto' && (compact || m !== 'compact') ? m : compact && w > 0 && w < compactWidth ? 'compact' : 'desktop',
    );
  }

  get expanded(): ReadonlyState<boolean> {
    return this.expandedState.asReadonly;
  }

  toggleExpanded(on = !this.expandedState.value): void {
    this.expandedState.set(on);
  }

  get fullscreen(): ReadonlyState<boolean> {
    return this.#fullscreen.asReadonly;
  }

  get fullscreenRequest(): ReadonlyState<boolean | undefined> {
    return this.#fullscreenRequest.asReadonly;
  }

  get fullscreenAvailable(): ReadonlyState<true | string> {
    return this.#fullscreenAvailable.asReadonly;
  }

  requestFullscreen(on = !this.#fullscreen.value): void {
    if (this.#fullscreenAvailable.value !== true) return;
    this.#fullscreenRequest.set(on);
  }

  setFullscreen(on: boolean): void {
    batch(() => {
      this.#fullscreen.set(on);
      this.#fullscreenRequest.set(undefined);
    });
  }

  setFullscreenAvailable(available: true | string): void {
    this.#fullscreenAvailable.set(available);
  }
}
