/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a scale bar says and how long it is (scale-bar §1), from how much a pixel is: no DOM, tested in Node.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { niceValue } from '@molstar/core/math/misc';

/** The longest a bar is, and the least room it is drawn in (px). */
export const ScaleBarWidth = 120;
export const ScaleBarLeast = 60;

export interface ScaleBarOptions {
  /** How much one CSS pixel is, in the caller's unit; `undefined`: nothing to measure. */
  readonly perPixel: ReadonlyState<number | undefined>;
  readonly maxWidth?: number;
  readonly minWidth?: number;
}

export interface ScaleBarModel {
  /** The length it stands for, in the caller's unit: the largest of 1, 2, 5 × 10ⁿ that fits; `undefined`: not drawn. */
  readonly value: ReadonlyState<number | undefined>;
  /** How long that is on the screen: whole px, so a change too small to see is none. */
  readonly width: ReadonlyState<number>;
  /** The room it has (px): the bar is no longer, and not drawn under `minWidth`. */
  setRoom(px: number): void;
}

export function scaleBar(options: ScaleBarOptions): ScaleBarModel {
  const { perPixel, maxWidth = ScaleBarWidth, minWidth = Math.min(ScaleBarLeast, maxWidth) } = options;
  const room = new State(maxWidth);
  const value = derive([perPixel, room], (per, px) =>
    per !== undefined && per > 0 && Number.isFinite(per) && px >= minWidth ? niceValue(px * per) : undefined,
  );
  return {
    value,
    width: derive([perPixel, value], (per, v) => (v === undefined ? 0 : Math.round(v / per!))),
    setRoom: (px) => room.set(Math.max(0, Math.min(maxWidth, Math.floor(px)))),
  };
}
