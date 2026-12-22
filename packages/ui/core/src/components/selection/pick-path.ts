/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pick along a path (selection §2): its steps from the root and the step it is at, as a menu's title row and a
// breadcrumb read them. The path is the app's to hold and move.

/** One step of a path from the root: its level, the app's id and its words. */
export interface PickStep<L> {
  readonly level: L;
  readonly id: string;
  readonly label: string;
}
