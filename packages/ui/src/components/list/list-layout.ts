/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A grouped list's entries as one flat column (list §2): heads, rows and the bodies opened under rows, each with its
// height and offset, and the window of entries to have in the DOM. DOM-free: typed arrays rebuilt on a change of what
// shows, read on a scroll without allocating (list §4).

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
 * The flat column of a grouped list (list §2): each entry's kind, group, row and offset; the heads and rows as the
 * keyboard walks them (`nav`: no bodies); the window `[first, last)`. Built on a change of what shows; `place` on a scroll
 * only reads.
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
  /** Each group's head entry (by group index). */
  heads = new Int32Array(4);
  /** The heads and rows as the keyboard walks them: their entries, in order. */
  nav = new Int32Array(16);
  navCount = 0;
  /** The window: the entries to have in the DOM. */
  first = 0;
  last = 0;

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
    const { kinds, group, row, offsets, heads, nav } = this;
    let i = 0;
    let k = 0;
    let y = 0;
    for (let g = 0; g < src.groups; g++) {
      heads[g] = i;
      nav[k++] = i;
      kinds[i] = HeadEntry;
      group[i] = g;
      row[i] = -1;
      offsets[i++] = y;
      y += src.headHeight;
      if (src.folded(g)) continue;
      const rows = src.rows(g);
      for (let r = 0; r < rows; r++) {
        nav[k++] = i;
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
    this.navCount = k;
    this.first = Math.min(this.first, n);
    this.last = Math.min(this.last, n);
  }

  /** The entry at `y` (px): the last whose top is at or above it, within the column. */
  indexAt(y: number): number {
    const n = this.count;
    if (n === 0) return 0;
    const o = this.offsets;
    let lo = 0;
    let hi = n - 1;
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (o[mid] <= y) lo = mid;
      else hi = mid - 1;
    }
    return lo;
  }

  /**
   * Places the window for a scroll at `top` over a view `view` high (list §2): kept while what shows and `ahead` px each
   * way past it are in it, so a scroll within it reads two offsets and returns; past that (or at `rest`), a screenful each
   * way. `extend` px more below (a fold that plays: what it uncovers is made). True when the window moved.
   */
  place(top: number, view: number, ahead: number, rest: boolean, extend = 0): boolean {
    const n = this.count;
    const o = this.offsets;
    const total = o[n];
    const lo = Math.max(0, top - ahead);
    const hi = Math.min(total, top + view + extend + ahead);
    if (!rest && this.last <= n && o[this.first] <= lo && (this.last === n || o[this.last] >= hi)) return false;
    const first = n ? this.indexAt(top - view) : 0;
    const last = n ? Math.min(n, this.indexAt(top + 2 * view + extend) + 1) : 0;
    if (first === this.first && last === this.last) return false;
    this.first = first;
    this.last = last;
    return true;
  }

  #reserve(n: number, groups: number): void {
    if (this.kinds.length < n) {
      const size = Math.max(n, 2 * this.kinds.length);
      this.kinds = new Uint8Array(size);
      this.group = new Int32Array(size);
      this.row = new Int32Array(size);
      this.nav = new Int32Array(size);
      this.offsets = new Float64Array(size + 1);
    }
    if (this.heads.length < groups) this.heads = new Int32Array(Math.max(groups, 2 * this.heads.length));
  }
}
