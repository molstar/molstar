/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The host of an edited field for its tests (field §3): a value applied some frames after the field told it, as an app
// that runs a command for each does. `frame` publishes what the field offered, then applies what is due.

import type { State } from '@molstar/core/reactive';
import type { FieldGesture } from '../components/field/field-binding.js';
import { flush, flushFrame } from '../dom/index.js';
import { state } from '../state.js';

/** A host of one value that applies each change `late` frames after it was told; its steps counted. */
export class LateHost<T> {
  readonly value: State<T>;
  readonly told: T[] = [];
  steps = 0;
  cancels = 0;
  #before: T;
  #queue: { v: T; at: number }[] = [];
  #frame = 0;
  constructor(
    initial: T,
    readonly late: number,
  ) {
    this.value = state<T>(initial);
    this.#before = initial;
  }
  set = (v: T) => {
    this.told.push(v);
    if (this.late) this.#queue.push({ v, at: this.#frame + this.late });
    else this.value.set(v);
  };
  readonly gesture: FieldGesture = {
    begin: () => {
      this.#before = this.told.at(-1) ?? this.value.value;
    },
    commit: () => void this.steps++,
    cancel: () => {
      this.cancels++;
      this.set(this.#before);
    },
  };
  frame(n = 1) {
    for (let i = 0; i < n; i++) {
      flushFrame();
      this.#frame++;
      while (this.#queue.length && this.#queue[0].at <= this.#frame) this.value.set(this.#queue.shift()!.v);
      flush();
    }
  }
}
