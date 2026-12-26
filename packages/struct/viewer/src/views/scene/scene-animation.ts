/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Animation in Scene's lower half (viewer › Animation): whether it shows in the inspector's place, what plays, and its
// model, kept while the viewer lives (what was set in it is there the next time). The viewer's, not Scene's view: a
// command turns it on while Scene is not mounted. DOM-free; the panel is a chunk (`views/animation/`).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { Pieces, StructPieceId } from '../../pieces.js';
import type { AnimationModel } from '../animation/animation-model.js';
import { playingNow, titlesOf } from '../animation/playing.js';
import { SceneViewId } from './scene-state-tree.js';

/** The section of Scene it is (`view.open`). */
export const AnimationSection = 'animation';
/** The toolbar's button: the piece a host changes or leaves out (viewer › Composition, Pieces). */
export const AnimationButton = 'core.scene-toolbar.animation' satisfies StructPieceId;

/** What it needs of its host: the viewer, or a page's panels. */
export interface SceneAnimationHost {
  readonly plugin: StructPlugin;
  readonly places: { readonly pieces: Pieces };
  /** Whether a view is a panel here (Scene: a tab, or mounted in a page's element): with no Scene there is none. */
  isPanel(id: string): boolean;
}

export class SceneAnimation {
  readonly #on = new State(false);
  /** Whether it shows in the inspector's place; off as the viewer starts. */
  readonly on: ReadonlyState<boolean> = this.#on.asReadonly;
  /** What plays now, in words ("Camera spin"); none. */
  readonly playing: ReadonlyState<string | undefined>;
  /** Whether the plugin plays anything and the host left it in: else no button, and nothing leads to it. */
  readonly there: boolean;
  #model: AnimationModel | undefined;

  constructor(host: SceneAnimationHost) {
    const { plugin, places } = host;
    this.there =
      host.isPanel(SceneViewId) &&
      (plugin.commands.get('trajectory.play') !== undefined || plugin.commands.get('animation.play') !== undefined) &&
      !places.pieces.out(AnimationButton);
    this.playing = this.there
      ? derive(playingNow(plugin), (all) => titlesOf(all) || undefined)
      : new State<string | undefined>(undefined);
  }

  show(): void {
    if (this.there) this.#on.set(true);
  }

  /** What the inspector showed is there again; what plays goes on. */
  hide(): void {
    this.#on.set(false);
  }

  toggle(): void {
    if (this.on.value) this.hide();
    else this.show();
  }

  dispose(): void {
    this.#model?.dispose();
  }

  /** Its model as it draws, at what plays (its Stop): the one kept, else `make`'s. */
  model(make: () => AnimationModel): AnimationModel {
    this.#model ??= make();
    const now = this.#model.playing.value;
    if (now) this.#model.picked.set(now);
    return this.#model;
  }
}
