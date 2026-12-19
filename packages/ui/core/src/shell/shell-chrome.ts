/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ViewRef } from './layout.js';
import { type OpenLayer, type ShellMode, type ShellViewDef, viewIdOf } from './shell-types.js';

/**
 * The layers over the layout and the frame's chrome (shell §2, §3.9), a collaborator of `ShellModel`: the card, the
 * page and the modal; expanded and fullscreen; the shell's width, the main area's size and the mode.
 */
export class ShellChrome {
  readonly cardState = new State<OpenLayer | undefined>(undefined);
  readonly pageState = new State<OpenLayer | undefined>(undefined);
  readonly modalState = new State<OpenLayer | undefined>(undefined);
  readonly widthState = new State(0);
  readonly areaState = new State({ width: 0, height: 0 });
  readonly modeOptionState: State<'auto' | ShellMode>;
  readonly modeState: ReadonlyState<ShellMode>;
  /** Expanded (shell §3.9): the shell's chrome away, the main area takes the shell. */
  readonly expandedState = new State(false);
  readonly #fullscreen = new State(false);
  readonly #fullscreenRequest = new State<boolean | undefined>(undefined);
  readonly #fullscreenAvailable: State<true | string>;
  readonly #view: (id: string) => ShellViewDef | undefined;

  constructor(
    modeOption: 'auto' | ShellMode,
    compactWidth: number,
    fullscreenUnavailable: string,
    view: (id: string) => ShellViewDef | undefined,
  ) {
    this.#view = view;
    this.#fullscreenAvailable = new State<true | string>(fullscreenUnavailable);
    this.modeOptionState = new State<'auto' | ShellMode>(modeOption);
    this.modeState = derive([this.widthState, this.modeOptionState], (w, m) =>
      m !== 'auto' ? m : w > 0 && w < compactWidth ? 'compact' : 'desktop',
    );
  }

  /** Opens a view in its layer (a card, a page or a modal; shell §3.6): a card opened from another remembers it. */
  open(ref: ViewRef, def: ShellViewDef, anchor?: Element): void {
    const open: OpenLayer = { ref, def, anchor };
    if (def.home === 'card') {
      // A card opened from another remembers it (its Back), its anchor dropped (it may leave the page). A card
      // already in the chain cuts it there (the chain never grows past the cards a person went through).
      let back: OpenLayer | undefined = this.cardState.value && { ...this.cardState.value, anchor: undefined };
      for (let at: OpenLayer | undefined = back; at; at = at.back) {
        if (at.ref === ref) {
          back = at.back;
          break;
        }
      }
      this.pageState.set(undefined);
      this.cardState.set(back ? { ...open, back } : open);
    } else if (def.home === 'page') {
      this.cardState.set(undefined);
      this.pageState.set(open);
    } else this.modalState.set(open);
  }

  /** Views unregistered: what showed any of them in a layer goes. */
  dropViews(removed: ReadonlySet<string>): void {
    for (const layer of [this.cardState, this.pageState, this.modalState]) {
      if (layer.value && removed.has(viewIdOf(layer.value.ref))) layer.set(undefined);
    }
  }

  /** A ref open in a layer leaves it (a card, a page, a modal); false when it is open in none. */
  closeLayer(ref: ViewRef): boolean {
    for (const layer of [this.cardState, this.pageState, this.modalState]) {
      if (layer.value?.ref !== ref) continue;
      layer.set(undefined);
      return true;
    }
    return false;
  }

  /** Whether a ref is open in a layer (a card, a page, a modal). */
  layered(ref: ViewRef): boolean {
    return this.cardState.value?.ref === ref || this.pageState.value?.ref === ref || this.modalState.value?.ref === ref;
  }

  get card(): ReadonlyState<OpenLayer | undefined> {
    return this.cardState.asReadonly;
  }

  get page(): ReadonlyState<OpenLayer | undefined> {
    return this.pageState.asReadonly;
  }

  get modal(): ReadonlyState<OpenLayer | undefined> {
    return this.modalState.asReadonly;
  }

  /** Where a card's Back goes: the first card in its chain still registered; none hides Back (shell §3.6). */
  backTarget(open: OpenLayer | undefined): OpenLayer | undefined {
    let back = open?.back;
    while (back && this.#view(viewIdOf(back.ref)) !== back.def) back = back.back;
    return back;
  }

  back(): boolean {
    const back = this.backTarget(this.cardState.value);
    if (!back) return false;
    this.cardState.set(back);
    return true;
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
