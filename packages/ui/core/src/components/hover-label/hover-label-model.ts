/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';

// What a hover label shows (hover-label §1), without DOM.

/** A run of a formatted hover line: text only (shown by `textContent`, never as markup). */
export interface HoverRun {
  readonly text: string;
  readonly bold?: boolean;
  readonly italic?: boolean;
  readonly small?: boolean;
  readonly code?: boolean;
  readonly sub?: boolean;
  readonly sup?: boolean;
  /** Link text: shown as a link, not followed (a label takes no pointer). */
  readonly link?: boolean;
}

/** A formatted line: its runs; `item`, a list item (indented). */
export interface HoverRichLine {
  readonly runs: readonly HoverRun[];
  readonly item?: boolean;
}

/** A hover label's line: plain text or formatted runs. The first line, whichever, is the title (hover-label §1). */
export type HoverLine = string | HoverRichLine;

/** What a hover label shows: its lines, empty when nothing is hovered. */
export interface HoverLabelModel {
  readonly lines: ReadonlyState<readonly HoverLine[]>;
}

/** Where the label is: a corner of what it is drawn over, or beside the pointer. */
export type HoverAt = 'corner' | 'top-right' | 'cursor';
