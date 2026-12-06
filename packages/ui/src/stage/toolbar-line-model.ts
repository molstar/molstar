/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';

// The toolbar line's fit (stage §3.2), DOM-free: widths in, a fit out (`lineFit`, pure), held by `ToolbarLineModel`,
// which refits only when a width or an item changes (a write or a resize), never per frame.

/** How the line fits: every segment (`full`), the view as one menu (`view-menu`), or the whole line one menu. */
export type LineFit = 'full' | 'view-menu' | 'one-menu';

/** The line's fit and how many of the options' fields are on it (the rest under its ⋯). */
export interface LineLayout {
  readonly fit: LineFit;
  readonly shown: number;
}

/** Below this free width (px) the view segment is one menu (`ToolbarLineProps.viewMenuBelow`'s default). */
export const ToolbarLineViewMenuBelow = 800;

/**
 * The line's declared sizes (px), as its styles draw them: the edge in from the free rectangle, the gap between
 * segments, a segment's pad, a button, the gap between fields, the options' ⋯ and the "View" menu's button.
 */
export const LineSizes = {
  edge: 8,
  gap: 8,
  pad: 4,
  button: 28,
  fieldGap: 4,
  more: 28,
  viewMenu: 72,
} as const;

/** What the fit reads: widths in px (declared or measured once), counts of buttons. */
export interface LineWidths {
  /** The free width: the content's rectangle's (the line is `LineSizes.edge` in from each side); 0 while unknown. */
  readonly free: number;
  /** The stage is compact (`StageModel.compact`). */
  readonly compact: boolean;
  /** The chip's width (measured); 0 without one. */
  readonly chip: number;
  /** The tool group's buttons. */
  readonly tools: number;
  /** The options' fields' declared widths, in order. */
  readonly options: readonly number[];
  /** The view segment's buttons. */
  readonly view: number;
  readonly viewMenuBelow: number;
}

/** The fields that fit in `room` px, in order, keeping room for the ⋯ while any is left out. */
function fieldsIn(room: number, options: readonly number[]): number {
  const s = LineSizes;
  let used = 0;
  let shown = 0;
  for (let i = 0; i < options.length; i++) {
    const width = (i > 0 ? s.fieldGap : 0) + options[i];
    const more = i + 1 < options.length ? s.fieldGap + s.more : 0;
    if (used + width + more > room) break;
    used += width;
    shown++;
  }
  return shown;
}

/**
 * The line's fit (stage §3.2), pure: compact, one menu; else `full` from `viewMenuBelow` of free width up, `view-menu`
 * below it, the options' fields shrinking first under their ⋯ by their declared widths; a line where not even the ⋯
 * fits beside the chip, the tools and the view is one menu. The chip never yields. Unknown width: `full`, every field.
 */
export function lineFit(w: LineWidths): LineLayout {
  const all = w.options.length;
  if (w.compact) return { fit: 'one-menu', shown: 0 };
  if (w.free <= 0) return { fit: 'full', shown: all };
  const s = LineSizes;
  const line = w.free - 2 * s.edge;
  const fits: readonly LineFit[] = w.free >= w.viewMenuBelow ? ['full', 'view-menu'] : ['view-menu'];
  for (const fit of fits) {
    let fixed = 0;
    let segments = 0;
    if (w.chip > 0) {
      fixed += w.chip;
      segments++;
    }
    if (w.tools > 0) {
      fixed += 2 * s.pad + w.tools * s.button;
      segments++;
    }
    if (w.view > 0) {
      fixed += 2 * s.pad + (fit === 'full' ? w.view * s.button : s.viewMenu);
      segments++;
    }
    if (all > 0) {
      fixed += 2 * s.pad;
      segments++;
    }
    const room = line - fixed - Math.max(0, segments - 1) * s.gap;
    const shown = fieldsIn(room, w.options);
    // every field, or some with the ⋯ beside them, or none and the ⋯ alone
    if (shown === all || room >= (shown > 0 ? 0 : s.more)) return { fit, shown };
  }
  return { fit: 'one-menu', shown: 0 };
}

export interface ToolbarLineModelOptions {
  /** Whether the stage is compact (`StageModel.compact`). */
  compact: ReadonlyState<boolean>;
  /** Below this free width (px) the view segment is one menu (default `ToolbarLineViewMenuBelow`, 800). */
  viewMenuBelow?: number;
}

const sameWidths = (a: readonly number[], b: readonly number[]) =>
  a === b || (a.length === b.length && a.every((x, i) => x === b[i]));

/**
 * The toolbar line's state (stage §3.2): its widths (the free width and the chip's, measured by the view; the items'
 * counts and the fields' declared widths, written as they change) and the fit derived from them, refitted only when one
 * of them changes (`fits` counts them): never per frame.
 */
export class ToolbarLineModel {
  readonly #free = new State(0);
  readonly #chip = new State(0);
  readonly #tools = new State(0);
  readonly #view = new State(0);
  readonly #options = new State<readonly number[]>([], sameWidths);
  #fits = 0;

  /** Below this free width (px) the view segment is one menu. */
  readonly viewMenuBelow: number;
  /** The fit, and how many fields are on the line. */
  readonly layout: ReadonlyState<LineLayout>;

  constructor(options: ToolbarLineModelOptions) {
    const below = (this.viewMenuBelow = options.viewMenuBelow ?? ToolbarLineViewMenuBelow);
    this.layout = derive(
      [this.#free, options.compact, this.#chip, this.#tools, this.#options, this.#view],
      (free, compact, chip, tools, opts, view) => {
        this.#fits++;
        return lineFit({ free, compact, chip, tools, options: opts, view, viewMenuBelow: below });
      },
      (a, b) => a.fit === b.fit && a.shown === b.shown,
    );
  }

  /** How many times the fit was computed (a test's count: one per change of a width or an item). */
  get fits(): number {
    return this.#fits;
  }

  /** The free width (px), measured once a resize, or given. */
  setFree(px: number): void {
    this.#free.set(Math.max(0, Math.round(px)));
  }

  /** The chip's width (px), measured once a resize; 0 when it goes. */
  setChip(px: number): void {
    this.#chip.set(Math.max(0, Math.round(px)));
  }

  /** The items: the tools' and the view's buttons, the fields' declared widths. */
  setItems(tools: number, options: readonly number[], view: number): void {
    this.#tools.set(tools);
    this.#options.set(options);
    this.#view.set(view);
  }
}
