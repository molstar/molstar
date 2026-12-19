/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Interval } from '@molstar/core/data/int/interval';
import { SortedArray } from '@molstar/core/data/int/sorted-array';

// A grouped list's entries as one flat column (list §2): heads, rows and the bodies opened under rows, each with its
// height and offset (the window over them is `listWindow`'s). DOM-free: typed arrays rebuilt on a change of what shows.

/** An entry's kind: a group's head. */
export const HeadEntry = 0;
/** An entry's kind: a row. */
export const RowEntry = 1;
/** An entry's kind: the body opened under a row (`detail`). */
export const DetailEntry = 2;

/** What `ListLayout.build` reads of the groups (by index): their rows, folds, open rows and heights. */
export interface LayoutSource {
  readonly groups: number;
  rows(group: number): number;
  folded(group: number): boolean;
  /** Whether a row has its body open under it. */
  opened(group: number, row: number): boolean;
  readonly headHeight: number;
  readonly rowHeight: number;
  /** The height of a row's open body: measured, else an estimate. */
  detailHeight(group: number, row: number): number;
}

/**
 * The flat column of a grouped list (list §2): each entry's kind, group, row and offset (the keyboard walks every entry,
 * in order). Built on a change of what shows; the window over it is `listWindow`'s (its `offsets`).
 */
export class ListLayout {
  /** The entries. */
  count = 0;
  kinds = new Uint8Array(16);
  /** Each entry's group index. */
  group = new Int32Array(16);
  /** Each entry's row index in its group (-1: a head). */
  row = new Int32Array(16);
  /** Each entry's top (px); `offsets[count]` the column's height. */
  offsets = new Float64Array(17);
  /** The groups. */
  groups = 0;
  /** Each group's head entry (by group index). */
  heads = new Int32Array(4);

  /** The column's height (px). */
  get total(): number {
    return this.offsets[this.count];
  }

  /** The entries anew from `src` (a change of the groups, a fold, an open row, a height); the window kept. */
  build(src: LayoutSource): void {
    let n = 0;
    for (let g = 0; g < src.groups; g++) {
      n++;
      if (src.folded(g)) continue;
      const rows = src.rows(g);
      n += rows;
      for (let r = 0; r < rows; r++) if (src.opened(g, r)) n++;
    }
    this.#reserve(n, src.groups);
    const { kinds, group, row, offsets, heads } = this;
    let i = 0;
    let y = 0;
    for (let g = 0; g < src.groups; g++) {
      heads[g] = i;
      kinds[i] = HeadEntry;
      group[i] = g;
      row[i] = -1;
      offsets[i++] = y;
      y += src.headHeight;
      if (src.folded(g)) continue;
      const rows = src.rows(g);
      for (let r = 0; r < rows; r++) {
        kinds[i] = RowEntry;
        group[i] = g;
        row[i] = r;
        offsets[i++] = y;
        y += src.rowHeight;
        if (!src.opened(g, r)) continue;
        kinds[i] = DetailEntry;
        group[i] = g;
        row[i] = r;
        offsets[i++] = y;
        y += src.detailHeight(g, r);
      }
    }
    offsets[i] = y;
    this.count = n;
    this.groups = src.groups;
  }

  /**
   * Entry `i` is `h` px high now (a body measured): the offsets after it move by the difference, in place; nothing else
   * is built (list §4). False when its height is unchanged.
   */
  resize(i: number, h: number): boolean {
    const o = this.offsets;
    const d = h - (o[i + 1] - o[i]);
    if (d === 0) return false;
    for (let j = i + 1; j <= this.count; j++) o[j] += d;
    return true;
  }

  /** The entry at `y` (px): the last whose top is at or above it (core's `SortedArray` search); -1 with none. */
  entryAt(y: number): number {
    const o = this.offsets;
    let a = SortedArray.findPredecessorIndexInInterval(
      o as unknown as SortedArray,
      y,
      Interval.ofBounds(0, this.count + 1),
    );
    if (a >= this.count || o[a] > y) a--;
    return a;
  }

  /** The offsets as `listWindow` takes them: each entry's top and the column's height (a view, made a build). */
  column(): Float64Array {
    return this.offsets.subarray(0, this.count + 1);
  }

  #reserve(n: number, groups: number): void {
    if (this.kinds.length < n) {
      const size = Math.max(n, 2 * this.kinds.length);
      this.kinds = new Uint8Array(size);
      this.group = new Int32Array(size);
      this.row = new Int32Array(size);
      this.offsets = new Float64Array(size + 1);
    }
    if (this.heads.length < groups) this.heads = new Int32Array(Math.max(groups, 2 * this.heads.length));
  }
}
