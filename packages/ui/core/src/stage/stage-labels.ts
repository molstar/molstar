/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage's own words (stage §2): a module of their own, so a corner stack outside the stage (the shell's folded
// bands, shell §2.1) loads them without the stage.

/** The stage's own text (English by default, `DefaultStageLabels`): its corner stacks' and its card's (§2). */
export interface StageLabels {
  /** A corner stack's button for its `n` parts not shown. */
  more(n: number): string;
  /** A corner stack's button back to `max` parts. */
  fewer: string;
  /** A card's Fold, Unfold and Close. */
  fold: string;
  unfold: string;
  close: string;
}

export const DefaultStageLabels: StageLabels = {
  more: (n) => `${n} more`,
  fewer: 'Fewer',
  fold: 'Fold',
  unfold: 'Unfold',
  close: 'Close',
};
