/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.audio` (plugin › Models › Audio): the one audio player of descriptions, as states a view binds (the
// Story card's audio bar). Written only by the audio feature's commands and its player's reports.

import { batch, type ReadonlyState, State } from '@molstar/core/reactive';

/** `idle`: nothing open, or stopped; `loading`: its bytes being read; `failed`: refused, unreadable or unplayable. */
export type AudioPlayState = 'idle' | 'loading' | 'playing' | 'paused' | 'failed';

export interface AudioModelPatch {
  readonly src?: string | undefined;
  readonly state?: AudioPlayState;
  readonly time?: number;
  readonly duration?: number;
}

export class AudioModel {
  readonly #src = new State<string | undefined>(undefined);
  readonly #state = new State<AudioPlayState>('idle');
  readonly #time = new State(0);
  readonly #duration = new State(0);

  /** The location the playing (or last) link named; none after `audio.close`. */
  readonly src: ReadonlyState<string | undefined> = this.#src.asReadonly;
  readonly state: ReadonlyState<AudioPlayState> = this.#state.asReadonly;
  /** The position, in seconds. */
  readonly time: ReadonlyState<number> = this.#time.asReadonly;
  /** The length, in seconds (0 until the player knows it). */
  readonly duration: ReadonlyState<number> = this.#duration.asReadonly;

  /** The feature's write: the fields given, at once. */
  set(patch: AudioModelPatch): void {
    batch(() => {
      if ('src' in patch) this.#src.set(patch.src);
      if (patch.state !== undefined) this.#state.set(patch.state);
      if (patch.time !== undefined) this.#time.set(patch.time);
      if (patch.duration !== undefined) this.#duration.set(patch.duration);
    });
  }
}
