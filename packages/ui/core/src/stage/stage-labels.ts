/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type CornerStackLabels, DefaultCornerStackLabels } from '../components/corner-stack/corner-stack.js';

/** The stage's own text (English by default, `DefaultStageLabels`): its corner stacks' and its card's (§2). */
export interface StageLabels extends CornerStackLabels {
  /** A card's Fold, Unfold and Close. */
  fold: string;
  unfold: string;
  close: string;
}

export const DefaultStageLabels: StageLabels = {
  ...DefaultCornerStackLabels,
  fold: 'Fold',
  unfold: 'Unfold',
  close: 'Close',
};
