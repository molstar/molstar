/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State, type Subscription } from '@molstar/core/reactive';
import type { StageTimers } from './stage-model.js';

// The toolbar line's state (stage §3.2), DOM-free: its fit, widths in and a fit out (`lineFit`, pure), refitted only
// when a width or an item changes (a write or a resize), never per frame; and its idle hide, on injectable timers.

/**
 * How the line fits: every item in its own form (`full`), some of the view in its one menu (`view-menu`), the tools
 * folded into the line's one menu (`one-menu`), or compact with the items kept (`compact`: the active tool, the
 * activity narrow, the subject's icon, the rest in the view's menu).
 */
export type LineFit = 'full' | 'view-menu' | 'one-menu' | 'compact';

/**
 * An item's form: `full` (icon and words, or a field at its width), `icon` (its words the tip), `narrow` (an activity's
 * icons), `min` (the subject at its least width), `menu` (a row of its segment's menu or of the line's one menu).
 */
export type LineForm = 'full' | 'icon' | 'narrow' | 'min' | 'menu';

/** Where an item is drawn, in the line's order (the chip first, never an item). */
export type LineSegment = 'tools' | 'activity' | 'subject' | 'option' | 'view';

/** One item of the fit: its segment, its priority and its ladder of forms with their widths (px). */
export interface LineItem {
  readonly segment: LineSegment;
  /** Higher yields later; ties go to the later item. */
  readonly priority: number;
  /** Its forms, widest first. */
  readonly forms: readonly LineForm[];
  /** Each form's width (px), declared or measured once; a `menu` form's is 0. */
  readonly widths: readonly number[];
  /** Kept on the line under compact, in its last form that is not `menu`. */
  readonly keep?: boolean;
  /**
   * A view item without a priority of its own: in its menu below `viewMenuBelow` of free width, as the line was built.
   * An item with its own priority is placed by the fit alone.
   */
  readonly byWidth?: boolean;
}

/** The items' default priorities (stage §3.2, Items yield by priority): the line's order without priorities. */
export const LinePriority = { option: 10, view: 20, subject: 25, tools: 30, activity: 40 } as const;

/** The line's fit, how many option fields are on it (the rest under its ⋯) and each item's form. */
export interface LineLayout {
  readonly fit: LineFit;
  readonly shown: number;
  /** Each item's form: an index into its `forms`, in the items' order. */
  readonly steps: readonly number[];
}

/** Below this free width (px) the view segment is one menu (`ToolbarLineProps.viewMenuBelow`'s default). */
export const ToolbarLineViewMenuBelow = 800;

/**
 * The line's declared sizes (px), as its styles draw them: the edge in from the free rectangle, the gap between
 * segments, a segment's pad, a button, the gap between fields, the options' ⋯, the "View" menu's button and a tool
 * group's separator (a hairline a unit in on each side).
 */
export const LineSizes = {
  edge: 8,
  gap: 8,
  pad: 4,
  button: 28,
  fieldGap: 4,
  more: 28,
  viewMenu: 72,
  separator: 9,
} as const;

/** What the fit reads: widths in px (declared or measured once). */
export interface LineWidths {
  /** The free width: the content's rectangle's (the line is `LineSizes.edge` in from each side); 0 while unknown. */
  readonly free: number;
  /** The stage is compact (`StageModel.compact`). */
  readonly compact: boolean;
  /** The chip's width (measured); 0 without one. */
  readonly chip: number;
  readonly viewMenuBelow: number;
  /** The items, in the line's order (`plainItems` for a line of plain tools, fields and view buttons). */
  readonly items?: readonly LineItem[];
  /** Without `items`: the tool group's buttons, the fields' declared widths and the view's buttons, at their defaults. */
  readonly tools?: number;
  readonly options?: readonly number[];
  readonly view?: number;
}

const ToolForms: readonly LineForm[] = ['full', 'menu'];
const FieldForms: readonly LineForm[] = ['full', 'menu'];
const ViewForms: readonly LineForm[] = ['full', 'icon', 'menu'];

/** A line of plain tools (`tools` buttons), fields (their widths) and view buttons (`view`), each at its defaults. */
export function plainItems(tools: number, options: readonly number[], view: number): LineItem[] {
  const s = LineSizes;
  const items: LineItem[] = [];
  if (tools > 0)
    items.push({ segment: 'tools', priority: LinePriority.tools, forms: ToolForms, widths: [tools * s.button, 0] });
  for (const w of options)
    items.push({ segment: 'option', priority: LinePriority.option, forms: FieldForms, widths: [w, 0] });
  for (let i = 0; i < view; i++)
    items.push({
      segment: 'view',
      priority: LinePriority.view,
      forms: ViewForms,
      widths: [s.button, s.button, 0],
      byWidth: true,
    });
  return items;
}

/** A fit being written (the model's scratch). */
interface LayoutBuffer {
  fit: LineFit;
  shown: number;
  steps: number[];
}

const last = (it: LineItem) => it.forms.length - 1;
/** Its last form on the line (not `menu`). */
const lastOnLine = (it: LineItem) => (it.forms[last(it)] === 'menu' ? last(it) - 1 : last(it));

/**
 * The line's width (px) with each item in its form `steps[i]`: the chip, the tools (or the one menu while they are
 * folded), the activity, the options (the subject, the fields on the line, the ⋯ while some are under it), the view (its
 * buttons, its menu while some are in it), a pad each side of a segment and a gap between.
 */
function lineWidth(items: readonly LineItem[], steps: readonly number[], chip: number): number {
  const s = LineSizes;
  let one = false;
  let tools = 0;
  let activity = 0;
  let options = 0;
  let fields = 0;
  let below = 0;
  let view = 0;
  let viewMenu = false;
  for (let i = 0; i < items.length; i++) {
    const it = items[i];
    const menu = it.forms[steps[i]] === 'menu';
    const w = it.widths[steps[i]];
    switch (it.segment) {
      case 'tools':
        if (menu) one = true;
        else tools += w;
        break;
      case 'activity':
        activity += w;
        break;
      case 'subject':
        options += w;
        fields++;
        break;
      case 'option':
        if (menu) below++;
        else {
          options += (fields > 0 ? s.fieldGap : 0) + w;
          fields++;
        }
        break;
      default:
        if (menu) viewMenu = true;
        else view += w;
    }
  }
  if (one) tools = s.button;
  if (below > 0 && !one) options += (fields > 0 ? s.fieldGap : 0) + s.more;
  if (viewMenu && !one) view += s.viewMenu;
  // each drawn segment its pads, a gap between (unrolled: a resize's refit allocates nothing)
  const segments = (chip > 0 ? 1 : 0) + +(tools > 0) + +(activity > 0) + +(options > 0) + +(view > 0);
  const pads = 2 * s.pad * (segments - (chip > 0 ? 1 : 0));
  return chip + tools + activity + options + view + pads + Math.max(0, segments - 1) * s.gap;
}

/**
 * The line's fit (stage §3.2, Items yield by priority), pure: each item starts in its first form (a view item without
 * a priority of its own, `byWidth`, in its menu below `viewMenuBelow` of free width); while the line does not fit, the item with the lowest priority that has a
 * next form takes it, ties to the later item; a line that still does not fit is one menu. The chip never yields. The
 * fit names the result: `one-menu` once the tools are folded, `view-menu` while some of the view is in its menu.
 * Compact: the items kept (`keep`) in their last form on the line, the tools' active one, the rest in the view's menu
 * (`compact`); with none kept, one menu. Unknown width: `full`, every item in its first form. Written into `out` when
 * given (the model's scratch: a refit allocates nothing).
 */
export function lineFit(w: LineWidths, out?: LineLayout): LineLayout {
  const items = w.items ?? plainItems(w.tools ?? 0, w.options ?? [], w.view ?? 0);
  const n = items.length;
  const o = (out ?? { fit: 'full', shown: 0, steps: [] }) as LayoutBuffer;
  const steps = o.steps;
  if (steps.length !== n) steps.length = n;
  let kept = false;
  for (let i = 0; i < n; i++) {
    steps[i] = 0;
    if (items[i].keep) kept = true;
  }
  o.shown = 0;
  if (w.compact) {
    for (let i = 0; i < n; i++) {
      const it = items[i];
      steps[i] = it.keep ? lastOnLine(it) : kept && it.segment === 'tools' ? 0 : last(it);
    }
    o.fit = kept ? 'compact' : 'one-menu';
    return o;
  }
  if (w.free > 0) {
    if (w.free < w.viewMenuBelow) for (let i = 0; i < n; i++) if (items[i].byWidth) steps[i] = last(items[i]);
    const line = w.free - 2 * LineSizes.edge;
    let fits = false;
    for (;;) {
      if (lineWidth(items, steps, w.chip) <= line) {
        fits = true;
        break;
      }
      let pick = -1;
      for (let i = 0; i < n; i++)
        if (steps[i] < last(items[i]) && (pick < 0 || items[i].priority <= items[pick].priority)) pick = i;
      if (pick < 0) break;
      steps[pick]++;
    }
    // not even every item yielded fits: the line is one menu
    if (!fits) {
      for (let i = 0; i < n; i++) steps[i] = last(items[i]);
      o.fit = 'one-menu';
      return o;
    }
  }
  // below `viewMenuBelow` a view of items without priorities is in its menu: so named with no view item too
  let below = w.free > 0 && w.free < w.viewMenuBelow;
  for (let i = 0; i < n && below; i++) if (items[i].segment === 'view' && !items[i].byWidth) below = false;
  o.fit = below ? 'view-menu' : 'full';
  for (let i = 0; i < n; i++) {
    const it = items[i];
    const menu = it.forms[steps[i]] === 'menu';
    if (it.segment === 'tools' && menu) o.fit = 'one-menu';
    else if (it.segment === 'view' && menu && o.fit === 'full') o.fit = 'view-menu';
    if (it.segment === 'option' && !menu) o.shown++;
  }
  return o;
}

function sameLayout(a: LineLayout, b: LineLayout): boolean {
  if (a.fit !== b.fit || a.shown !== b.shown || a.steps.length !== b.steps.length) return false;
  for (let i = 0; i < a.steps.length; i++) if (a.steps[i] !== b.steps[i]) return false;
  return true;
}

/** The same items (a layout write's check, not a frame's: written out to compare). */
const sameItems = (a: readonly LineItem[], b: readonly LineItem[]) =>
  a === b || JSON.stringify(a) === JSON.stringify(b);

export interface ToolbarLineModelOptions {
  /** Whether the stage is compact (`StageModel.compact`). */
  compact: ReadonlyState<boolean>;
  /** Below this free width (px) the view segment is one menu (default `ToolbarLineViewMenuBelow`, 800). */
  viewMenuBelow?: number;
  /** With no pointer move or key over the stage for this long (ms), the segments hide (`idle`); default off. */
  idleHideMs?: number;
  /** The timers the idle wait runs on (the globals by default, read at each call). */
  timers?: StageTimers;
}

/**
 * The idle wait's ticks: a quarter of `idleHideMs` each; the line goes idle after this many with no activity, so between
 * `idleHideMs` and a quarter more after the last. Why ticks: a move then writes a flag, never reads a clock (a clock's
 * number boxed on a move is 16 B a frame).
 */
const IdleTicks = 4;

const GlobalTimers: StageTimers = {
  setTimeout: (fn, ms) => setTimeout(fn, ms),
  clearTimeout: (id) => clearTimeout(id as ReturnType<typeof setTimeout>),
};

type Widths = { -readonly [K in keyof LineWidths]: LineWidths[K] };

/**
 * The toolbar line's state (stage §3.2): its widths (the free width and the chip's, measured by the view; the items,
 * their forms' widths declared or measured once, written as they change) and the fit from them, refitted only when one
 * of them changes (`fits` counts them): never per frame. The fit is written into a scratch, and copied out only when it
 * changed: a resize within a fit allocates nothing.
 */
export class ToolbarLineModel {
  readonly #w: Widths;
  /** Where a refit is written: copied out only when it changed. */
  readonly #scratch: LineLayout = { fit: 'full', shown: 0, steps: [] };
  readonly #layout: State<LineLayout>;
  readonly #compact: Subscription;
  #fits = 0;
  readonly #idle = new State(false);
  readonly #idleMs: number;
  readonly #timers: StageTimers;
  /** A pointer move or a key since the last tick. */
  #moved = false;
  /** Ticks with no activity. */
  #quiet = 0;
  #timer: unknown;
  #reduced = false;
  #disposed = false;
  readonly #check = () => this.#wake();

  /** Below this free width (px) the view segment is one menu. */
  readonly viewMenuBelow: number;
  /** The fit, and how many fields are on the line. */
  readonly layout: ReadonlyState<LineLayout>;
  /**
   * The segments are hidden: no pointer move or key for `idleHideMs` (at most a quarter more: the wait's ticks; never
   * without one, nor under reduced motion).
   */
  readonly idle: ReadonlyState<boolean>;

  constructor(options: ToolbarLineModelOptions) {
    const below = (this.viewMenuBelow = options.viewMenuBelow ?? ToolbarLineViewMenuBelow);
    this.#w = { free: 0, compact: options.compact.value, chip: 0, viewMenuBelow: below, items: [] };
    this.#fits++;
    this.layout = this.#layout = new State(lineFit(this.#w));
    this.#compact = options.compact.subscribe((c) => this.#set('compact', c));
    this.idle = this.#idle;
    this.#idleMs = options.idleHideMs ?? 0;
    this.#timers = options.timers ?? GlobalTimers;
    this.activity();
  }

  /**
   * A pointer move or a key over the stage: the segments show, and the idle wait starts over (at the next tick). A move
   * writes a flag, its timer runs on: 0 B a move.
   */
  activity(): void {
    if (this.#idleMs <= 0 || this.#disposed) return;
    this.#moved = true;
    if (this.#idle.value) this.#idle.set(false);
    if (this.#timer === undefined && !this.#reduced) this.#tick();
  }

  /** Reduced motion: the segments never hide (they show at once, and the wait stops). */
  setReducedMotion(on: boolean): void {
    this.#reduced = on;
    if (on) {
      this.#cancel();
      this.#idle.set(false);
    } else this.activity();
  }

  /** Stops the idle wait and the compact flag's subscription. */
  dispose(): void {
    this.#disposed = true;
    this.#cancel();
    this.#compact.unsubscribe();
  }

  #cancel(): void {
    if (this.#timer !== undefined) this.#timers.clearTimeout(this.#timer);
    this.#timer = undefined;
  }

  #tick(): void {
    this.#timer = this.#timers.setTimeout(this.#check, this.#idleMs / IdleTicks);
  }

  /** A tick: activity since the last starts the count over; `IdleTicks` quiet ones, idle (and no timer till the next). */
  #wake(): void {
    this.#timer = undefined;
    if (this.#disposed || this.#reduced) return;
    if (this.#moved) {
      this.#moved = false;
      this.#quiet = 0;
    } else this.#quiet++;
    if (this.#quiet >= IdleTicks) this.#idle.set(true);
    else this.#tick();
  }

  /** How many times the fit was computed (a test's count: one per change of a width or an item). */
  get fits(): number {
    return this.#fits;
  }

  /** The free width (px), measured once a resize, or given. */
  setFree(px: number): void {
    this.#set('free', Math.max(0, Math.round(px)));
  }

  /** The chip's width (px), measured once a resize; 0 when it goes. */
  setChip(px: number): void {
    this.#set('chip', Math.max(0, Math.round(px)));
  }

  /** The items, in the line's order (`plainItems` for plain tools, fields and view buttons). */
  setItems(items: readonly LineItem[]): void {
    if (sameItems(items, this.#w.items ?? [])) return;
    this.#w.items = items;
    this.#refit();
  }

  #set<K extends 'free' | 'chip' | 'compact'>(key: K, value: Widths[K]): void {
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
    if (!sameLayout(next, this.#layout.value))
      this.#layout.set({ fit: next.fit, shown: next.shown, steps: next.steps.slice() });
  }
}
