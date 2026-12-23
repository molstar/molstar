/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State, type Subscription } from '@molstar/core/reactive';

// How a line of items fits (item-line §2), DOM-free: widths in and each item's form out (`lineFit`, pure), refitted only
// when a width or an item changes (a write or a resize), never per frame.

/**
 * An item's form: `full` (its icon and words, or its own content at its width), `min` (its content at its least width),
 * `icon` (its icon alone, its words the tip), `menu` (a row of a menu).
 */
export type LineForm = 'full' | 'min' | 'icon' | 'menu';

/**
 * What the line shows: `full`, nothing in a menu; `menus`, some of it in its blocks' menus; `one-menu`, some in the
 * line's own menu, which then holds every row; `compact`, the items kept and the rest in one menu.
 */
export type LineFit = 'full' | 'menus' | 'one-menu' | 'compact';

/** The surface items stand on together, as the fit counts it. */
export interface FitBlock {
  readonly id: string;
  /** The width (px) of its own menu's button; none: its items' rows are in the line's menu. */
  readonly menu?: number;
  /** No pad: what stands in it draws its own surface. */
  readonly bare?: boolean;
}

/** One item of the fit: its block, its priority and its forms with their widths (px). */
export interface FitItem {
  readonly block: FitBlock;
  /** Higher yields later; ties go to the later item. */
  readonly priority: number;
  /** Its forms, widest first. */
  readonly forms: readonly LineForm[];
  /** Each form's width (px), declared or measured once; a `menu` form's is 0. */
  readonly widths: readonly number[];
  /** Kept on a compact line in its last form that is no menu's; `on`: so while it is the one on, and others are kept. */
  readonly keep?: boolean | 'on';
  /** Below this free width (px) it is in its menu whatever room there is. */
  readonly menuBelow?: number;
  /** A button: no gap to a button beside it. */
  readonly button?: boolean;
}

/** Each item's form: an index into its `forms`, in the items' order; and what the line shows. */
export interface LineLayout {
  readonly fit: LineFit;
  readonly steps: readonly number[];
}

/**
 * A line's sizes (px), as its styles draw them: the edge in from the free width on each side, the gap between blocks, a
 * block's pad, a button, the gap between what stands in a block, a separator between groups (a hairline a unit in on
 * each side).
 */
export interface LineSizes {
  readonly edge: number;
  readonly gap: number;
  readonly pad: number;
  readonly button: number;
  readonly itemGap: number;
  readonly separator: number;
}

export const DefaultLineSizes: LineSizes = { edge: 8, gap: 8, pad: 4, button: 28, itemGap: 4, separator: 9 };

/** What the fit reads. */
export interface LineWidths {
  /** The width the line and its edges may take (px); 0 while unknown. */
  readonly free: number;
  readonly compact: boolean;
  /** The items in the line's order, a block's side by side. */
  readonly items: readonly FitItem[];
  /** Default `DefaultLineSizes`. */
  readonly sizes?: LineSizes;
}

/** A fit being written (the model's scratch). */
interface LayoutBuffer {
  fit: LineFit;
  steps: number[];
}

const last = (it: FitItem) => it.forms.length - 1;
/** Its last form on the line. */
const lastOnLine = (it: FitItem) => (it.forms[last(it)] === 'menu' ? Math.max(0, last(it) - 1) : last(it));

/** Whether an item without a menu of its block's is in one: the line's menu shows, and holds every row. */
function anyInLineMenu(items: readonly FitItem[], steps: readonly number[]): boolean {
  for (let i = 0; i < items.length; i++)
    if (items[i].block.menu === undefined && items[i].forms[steps[i]] === 'menu') return true;
  return false;
}

/**
 * The line's width (px) with each item in its form `steps[i]`: every block that shows something its items, its menu's
 * button while some are in it, a gap between them and a pad on each side; the line's menu a block of its own; a gap
 * between blocks. Written out in one pass: a resize's refit allocates nothing.
 */
function lineWidth(items: readonly FitItem[], steps: readonly number[], s: LineSizes): number {
  const one = anyInLineMenu(items, steps);
  let width = one ? s.button + 2 * s.pad : 0;
  let blocks = one ? 1 : 0;
  let inner = 0;
  let parts = 0;
  let button = false;
  let below = false;
  for (let i = 0; i < items.length; i++) {
    const it = items[i];
    if (it.forms[steps[i]] === 'menu') below = true;
    else {
      const w = it.widths[steps[i]] ?? 0;
      if (w > 0) {
        inner += (parts > 0 && !(button && it.button) ? s.itemGap : 0) + w;
        button = !!it.button;
        parts++;
      }
    }
    if (i + 1 < items.length && items[i + 1].block.id === it.block.id) continue;
    if (below && !one) {
      inner += (parts > 0 ? s.itemGap : 0) + (it.block.menu ?? 0);
      parts++;
    }
    if (parts > 0) {
      width += inner + (it.block.bare ? 0 : 2 * s.pad);
      blocks++;
    }
    inner = 0;
    parts = 0;
    button = false;
    below = false;
  }
  return width + Math.max(0, blocks - 1) * s.gap;
}

/**
 * The line's fit (item-line §2), pure: each item starts in its first form (in its menu below its `menuBelow`); while the
 * line does not fit, the item with the lowest priority that has a next form takes it, ties to the later item; a line that
 * still does not fit is one menu, beside what has no menu form. Compact: the items kept (`keep`) in their last form on
 * the line, the rest in one menu; with none kept, one menu. Unknown width: every item in its first form. Written into
 * `out` when given (the model's scratch: a refit allocates nothing).
 */
export function lineFit(w: LineWidths, out?: LineLayout): LineLayout {
  const { items } = w;
  const s = w.sizes ?? DefaultLineSizes;
  const n = items.length;
  const o = (out ?? { fit: 'full', steps: [] }) as LayoutBuffer;
  const { steps } = o;
  if (steps.length !== n) steps.length = n;
  let kept = false;
  for (let i = 0; i < n; i++) {
    steps[i] = 0;
    if (items[i].keep === true) kept = true;
  }
  if (w.compact) {
    for (let i = 0; i < n; i++) {
      const { keep } = items[i];
      steps[i] = keep === true || (kept && keep === 'on') ? lastOnLine(items[i]) : last(items[i]);
    }
    o.fit = kept ? 'compact' : 'one-menu';
    return o;
  }
  if (w.free > 0) {
    for (let i = 0; i < n; i++) if (w.free < (items[i].menuBelow ?? 0)) steps[i] = last(items[i]);
    const room = w.free - 2 * s.edge;
    while (lineWidth(items, steps, s) > room) {
      let pick = -1;
      for (let i = 0; i < n; i++)
        if (steps[i] < last(items[i]) && (pick < 0 || items[i].priority <= items[pick].priority)) pick = i;
      if (pick < 0) {
        // not even every item yielded fits
        o.fit = 'one-menu';
        return o;
      }
      steps[pick]++;
    }
  }
  o.fit = 'full';
  if (anyInLineMenu(items, steps)) o.fit = 'one-menu';
  else for (let i = 0; i < n; i++) if (items[i].forms[steps[i]] === 'menu') o.fit = 'menus';
  return o;
}

function sameLayout(a: LineLayout, b: LineLayout): boolean {
  if (a.fit !== b.fit || a.steps.length !== b.steps.length) return false;
  for (let i = 0; i < a.steps.length; i++) if (a.steps[i] !== b.steps[i]) return false;
  return true;
}

/** The same items (a layout write's check, not a frame's: written out to compare). */
const sameItems = (a: readonly FitItem[], b: readonly FitItem[]) => a === b || JSON.stringify(a) === JSON.stringify(b);

export interface LineModelOptions {
  /** Whether the line is compact (a stage's `compact`). */
  compact: ReadonlyState<boolean>;
  sizes?: LineSizes;
}

type Widths = { -readonly [K in keyof LineWidths]: LineWidths[K] };

/**
 * The line's state (item-line §2): the free width and the items, and the fit from them, refitted only when one of them
 * changes (`fits` counts them): never per frame. The fit is written into a scratch, and copied out only when it changed:
 * a resize within a fit allocates nothing.
 */
export class LineModel {
  readonly #w: Widths;
  /** Where a refit is written: copied out only when it changed. */
  readonly #scratch: LineLayout = { fit: 'full', steps: [] };
  readonly #layout: State<LineLayout>;
  readonly #compact: Subscription;
  #fits = 1;

  /** The fit. */
  readonly layout: ReadonlyState<LineLayout>;

  constructor(options: LineModelOptions) {
    this.#w = { free: 0, compact: options.compact.value, items: [], sizes: options.sizes ?? DefaultLineSizes };
    this.layout = this.#layout = new State(lineFit(this.#w));
    this.#compact = options.compact.subscribe((c) => this.#set('compact', c));
  }

  /** Stops the compact flag's subscription. */
  dispose(): void {
    this.#compact.unsubscribe();
  }

  /** How many times the fit was computed (a test's count: one per change of a width or an item). */
  get fits(): number {
    return this.#fits;
  }

  /** The free width (px), measured once a resize, or given. */
  setFree(px: number): void {
    this.#set('free', Math.max(0, Math.round(px)));
  }

  /** The items, in the line's order. */
  setItems(items: readonly FitItem[]): void {
    if (sameItems(items, this.#w.items)) return;
    this.#w.items = items;
    this.#refit();
  }

  #set<K extends 'free' | 'compact'>(key: K, value: Widths[K]): void {
    if (this.#w[key] === value) return;
    this.#w[key] = value;
    this.#refit();
  }

  /**
   * The fit again, into the scratch; a copy shown if it changed. Why a copy: a shown value is never written again (a
   * batch compares a value set back with the one it started from).
   */
  #refit(): void {
    this.#fits++;
    const next = lineFit(this.#w, this.#scratch);
    if (!sameLayout(next, this.#layout.value)) this.#layout.set({ fit: next.fit, steps: next.steps.slice() });
  }
}
