/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { ShellLayers } from './layers.js';
import type { ShellChrome } from './shell-chrome.js';
import type { OpenLayer, ShellMode } from './shell-types.js';

/** No layer open: a shell without the part. */
const NoLayer = new State<OpenLayer | undefined>(undefined).asReadonly;

/**
 * What `ShellModel` reads of its chrome (shell §3.6, §3.7, §3.9; `ShellChrome`): the layers open over the layout, the
 * card's Back, Expand and Fullscreen, the measured sizes and the mode. A base of the model, so it stays one object.
 */
export class ShellPresentation {
  readonly #c: ShellChrome;

  readonly #layers: () => ShellLayers | undefined;

  /** `layers`: the layers' part, if the shell has it. */
  constructor(chrome: ShellChrome, layers: () => ShellLayers | undefined) {
    this.#c = chrome;
    this.#layers = layers;
  }

  get card(): ReadonlyState<OpenLayer | undefined> {
    return this.#layers()?.card ?? NoLayer;
  }

  get page(): ReadonlyState<OpenLayer | undefined> {
    return this.#layers()?.page ?? NoLayer;
  }

  get modal(): ReadonlyState<OpenLayer | undefined> {
    return this.#layers()?.modal ?? NoLayer;
  }

  /** Where a card's Back goes: the first card in its chain still registered; none hides Back (shell §3.6). */
  backTarget(open: OpenLayer | undefined): OpenLayer | undefined {
    return this.#layers()?.backTarget(open);
  }

  /** The card's Back (shell §3.6): the card it came from opens again in its place; false when it came from none. */
  back(): boolean {
    return this.#layers()?.back() ?? false;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Expand and Fullscreen (shell §3.9)

  /** Expanded (shell §3.9): the shell's chrome away, the main area takes the shell; not saved, left by a docked show. */
  get expanded(): ReadonlyState<boolean> {
    return this.#c.expandedState.asReadonly;
  }

  /** Expands (`true`), steps back (`false`), or toggles (no argument). */
  toggleExpanded(on = !this.#c.expandedState.value): void {
    this.#c.expandedState.set(on);
  }

  /** Whether the shell is fullscreen now (the view writes back what the browser did, its own Esc included). */
  get fullscreen(): ReadonlyState<boolean> {
    return this.#c.fullscreen;
  }

  /** What was asked of fullscreen (the view does it, then writes the result); undefined: nothing pending. */
  get fullscreenRequest(): ReadonlyState<boolean | undefined> {
    return this.#c.fullscreenRequest;
  }

  /** Whether fullscreen can be asked for here, or why not (an iframe that forbids it; headless: no screen). */
  get fullscreenAvailable(): ReadonlyState<true | string> {
    return this.#c.fullscreenAvailable;
  }

  /** Asks for fullscreen (or out of it); nothing where it is not available. */
  requestFullscreen(on?: boolean): void {
    this.#c.requestFullscreen(on);
  }

  /** The view's: what the browser did (and the request is done). */
  setFullscreen(on: boolean): void {
    this.#c.setFullscreen(on);
  }

  /** The view's: whether fullscreen can be asked for, or why not. */
  setFullscreenAvailable(available: true | string): void {
    this.#c.setFullscreenAvailable(available);
  }

  get area(): ReadonlyState<{ width: number; height: number }> {
    return this.#c.areaState.asReadonly;
  }

  /** The shell's own measured width (px; 0 while unmeasured, headless). */
  get width(): ReadonlyState<number> {
    return this.#c.widthState.asReadonly;
  }

  get mode(): ReadonlyState<ShellMode> {
    return this.#c.modeState;
  }

  /** The mode asked for (`ShellOptions.mode`, then `setModeOption`): `auto` follows the width. */
  get modeOption(): ReadonlyState<'auto' | ShellMode> {
    return this.#c.modeOptionState.asReadonly;
  }

  /** The mode from now on (shell §3.7): `auto` (by the width), `desktop` or `compact`, as a person picks it. Not saved. */
  setModeOption(mode: 'auto' | ShellMode): void {
    this.#c.modeOptionState.set(mode);
  }
}
