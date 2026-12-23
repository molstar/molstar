/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Layers (shell §3.6): a view in a card, a page or a modal over the layout, as a part (shell §2.2). No layout has them.
// DOM-free; the view draws them (`layer-hosts.tsx`).

import { listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ViewRef } from './layout.js';
import type { ShellModel } from './shell-model.js';
import type { PartHome, PartModel, ShellPart } from './shell-part.js';
import { type OpenLayer, type ShellViewDef, viewIdOf } from './shell-types.js';

/** What is open in the layers over the layout: the card, the page and the modal. */
export class ShellLayers {
  readonly cardState = new State<OpenLayer | undefined>(undefined);
  readonly pageState = new State<OpenLayer | undefined>(undefined);
  readonly modalState = new State<OpenLayer | undefined>(undefined);
  readonly #shell: ShellModel;

  constructor(shell: ShellModel) {
    this.#shell = shell;
    listen(shell.views, () => this.#dropViews());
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
  #dropViews(): void {
    for (const layer of [this.cardState, this.pageState, this.modalState]) {
      if (layer.value && !this.#shell.view(layer.value.ref)) layer.set(undefined);
    }
  }

  /** A placed view is shown: the card leaves (it shows in the card's place). */
  leaveCard(): void {
    if (this.cardState.value) this.cardState.set(undefined);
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
    while (back && this.#shell.view(viewIdOf(back.ref)) !== back.def) back = back.back;
    return back;
  }

  back(): boolean {
    const back = this.backTarget(this.cardState.value);
    if (!back) return false;
    this.cardState.set(back);
    return true;
  }
}

/** The layers' model as the shell has it (`layers`). */
export interface LayersModel extends PartModel {
  readonly api: ShellLayers;
}

/** The card, the page and the modal (shell §3.6) as a part (shell §2.2): the homes `card`, `page` and `modal`. */
export function layers(): ShellPart {
  return {
    id: 'layers',
    model({ shell }): LayersModel {
      const api = new ShellLayers(shell);
      const home: PartHome = { open: (ref, def, options) => api.open(ref, def, options.anchor) };
      return {
        api,
        homes: { card: home, page: home, modal: home },
        draws: (ref) => api.layered(ref),
        drawn: [api.card, api.page, api.modal],
        close: (ref) => api.closeLayer(ref),
        shown: () => api.leaveCard(),
      };
    },
  };
}
