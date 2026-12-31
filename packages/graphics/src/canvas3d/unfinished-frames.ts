/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { now } from '@molstar/core/util/now';
import { MaxFrameHoldMs } from './prepare.js';

/** Gets the time of a frame (ms), and whether none was unfinished before it */
type TakeTime = (ms: number, isAlone: boolean) => void;

/**
 * The frames a canvas sent that the GPU has not ended yet (`canvas.md §1`). A browser takes some five more while the GPU
 * is busy, and what the user does then shows only after all of them: a canvas that waits for them instead shows it next
 */
export class UnfinishedFrames {
  private _count = 0;
  /** those of before are not waited for (`clear`) */
  private generation = 0;
  /** when a frame was sent or ended last */
  private changed = 0;
  /** when one ended last */
  private ended = 0;
  /** without an answer from the GPU: when the last frame started and who takes its time */
  private last: { readonly start: number; readonly takeTime: TakeTime | undefined } | undefined;

  get count() {
    return this._count;
  }

  /** Whether `most` or more are unfinished; no longer than `MaxFrameHoldMs` on end, should the GPU not answer */
  reaches(most: number) {
    return this._count >= most && now() - this.changed < MaxFrameHoldMs;
  }

  /**
   * A frame started at `start` was sent. `takeTime` gets the time it took, if known: from its start, or from the end of
   * the one before where it waited for that. Where the GPU does not tell (WebGL1), nothing is counted, and its time is
   * that till the next frame, if none was left out between (`leaveOut`)
   */
  add(graphics: GraphicsContext, start: number, takeTime?: TakeTime) {
    if (!graphics.watchGpuCommands) {
      this.last?.takeTime?.(start - this.last.start, true);
      this.last = { start, takeTime };
      return;
    }
    const { generation } = this;
    const isAlone = this._count === 0;
    this._count += 1;
    this.changed = now();
    const end = (isKnown: boolean) => {
      if (this.generation !== generation) return;
      this._count -= 1;
      const { ended } = this;
      this.ended = this.changed = now();
      if (isKnown) takeTime?.(this.ended - Math.max(start, ended), isAlone);
    };
    // (not told within a caller's frame, whose commands are not submitted yet)
    graphics.watchGpuCommands().then(
      () => end(true),
      () => end(false),
    );
  }

  /** A display frame drew nothing: the time till the next is not that of the last */
  leaveOut() {
    this.last = undefined;
  }

  /** Another context, or none: those sent are not waited for */
  clear() {
    this.generation += 1;
    this._count = 0;
    this.last = undefined;
  }
}
