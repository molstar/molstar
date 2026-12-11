/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bands (shell §2.1, Bands): views laid along an edge of the content, over it or pushing it, as part of the stage. A band
// is a group of one view in the main area's `bands` (`BandNode`: its edge, its mode, its kept size, whether folded), so
// it is saved with the layout and moved by the one move (`DockTarget` `band`). DOM-free; the view draws them
// (`band-view.tsx`).

import { listen, type ReadonlyState } from '@molstar/core/reactive';
import {
  BandMaxShare,
  bandNearer,
  bandOf,
  type BandMode,
  type BandNode,
  bandsOf,
  DefaultBandSize,
  MinBandSize,
  type Rect,
  type ShellLayout,
  type Side,
  setBand,
  type ViewRef,
} from './layout.js';
import type { ShellModel } from './shell-model.js';
import {
  type ActOptions,
  type BandOptions,
  type ContentCorner,
  type Insets,
  regionSizeOf,
  type ShellViewDef,
  UnmeasuredArea,
  viewIdOf,
} from './shell-types.js';
import { stateOf } from './view-registry.js';

/** Where one band lies (shell §2.1, Bands): in the main area's px, its size across its edge, its mode. */
export interface BandBox {
  readonly ref: ViewRef;
  readonly edge: Side;
  readonly mode: BandMode;
  readonly rect: Rect;
  readonly size: number;
  /** What its content measures across its edge (px), or its default before it is measured. */
  readonly content: number;
  /** Folded to its header line (a band with a header: shell §2.1, A band's header): its body away. */
  readonly folded?: true;
}

/** A band's header line (px; shell §2.1, A band's header): its folded form too. */
export const BandHeaderSize = 28;

/**
 * Where the bands lie (shell §2.1, Bands): what the pushing bands take of each edge of the region's box (the main area
 * less the docked parts), what the bands over the content take of what is left, and each band's box.
 */
export interface BandGeometry {
  readonly push: Insets;
  readonly over: Insets;
  readonly boxes: readonly BandBox[];
}

const NoInsets: Insets = Object.freeze({ top: 0, right: 0, bottom: 0, left: 0 });

/** No band shows: nothing taken (the same object, so the free rectangle stays the docked one). */
export const NoBands: BandGeometry = Object.freeze({ push: NoInsets, over: NoInsets, boxes: Object.freeze([]) });

type Area = { readonly width: number; readonly height: number };

/** Across: a band at the top or the bottom (its size a height); else upright (a width). */
export const across = (edge: Side) => edge === 'top' || edge === 'bottom';

/** What `bandGeometry` reads of the model: the views, which are absent, what each band's content measures. */
export interface BandSources {
  readonly views: ReadonlyMap<string, ShellViewDef>;
  readonly absent: ReadonlySet<string>;
  readonly content: ReadonlyMap<ViewRef, number>;
  readonly maxShare: number;
}

/** The most a band takes across its edge: `maxShare` of the whole main area along it (not of what other bands leave). */
export function bandCap(edge: Side, area: Area, maxShare = BandMaxShare): number {
  const along = across(edge) ? area.height || UnmeasuredArea.height : area.width || UnmeasuredArea.width;
  return Math.max(MinBandSize, Math.floor(maxShare * along));
}

/**
 * The bands' boxes (shell §2.1, Bands), from the region's box `base` (the main area less the docked parts): the bands
 * that show (registered, not absent, not hidden, not folded), each its kept size or its content's (and its header's
 * line), at most its cap; a folded band with a header its header line alone.
 * Pushing bands first, from `base`'s edges inward (nearer the edge than the bands over the content), then the bands over
 * it from what they leave; at an edge in their order; top and bottom the whole width, the sides the height between.
 */
export function bandGeometry(base: Rect, area: Area, l: ShellLayout, src: BandSources): BandGeometry {
  const bands = bandsOf(l);
  if (!bands.length) return NoBands;
  const shown: { band: BandNode; def: ShellViewDef; mode: BandMode; head: number }[] = [];
  for (const b of bands) {
    const ref = b.views[0];
    const def = src.views.get(viewIdOf(ref));
    if (!def || src.absent.has(def.id) || l.hidden.includes(ref)) continue;
    const head = def.band?.header ? BandHeaderSize : 0;
    if (b.folded && !head) continue;
    shown.push({ band: b, def, mode: b.mode ?? def.band?.mode ?? 'over', head });
  }
  if (!shown.length) return NoBands;
  const boxes: BandBox[] = [];
  const stack = (mode: BandMode, within: Rect): Insets => {
    const inset = { top: 0, right: 0, bottom: 0, left: 0 };
    for (const edge of ['top', 'bottom', 'left', 'right'] as const) {
      for (const { band, def, mode: m, head } of shown) {
        if (m !== mode || band.edge !== edge) continue;
        const ref = band.views[0];
        const content = src.content.get(ref) ?? regionSizeOf(def.region?.size, edge, within) ?? DefaultBandSize;
        // one line at least, its cap at most (a stored size of any number: shell §2.1, Bands); folded, its header line
        const size = band.folded
          ? head
          : Math.max(MinBandSize, head, Math.min(band.size ?? content + head, bandCap(edge, area, src.maxShare)));
        const { x, y, width, height } = within;
        const at = inset[edge];
        const mid = Math.max(0, height - inset.top - inset.bottom);
        const rect: Rect =
          edge === 'top'
            ? { x, y: y + at, width, height: size }
            : edge === 'bottom'
              ? { x, y: y + height - at - size, width, height: size }
              : edge === 'left'
                ? { x: x + at, y: y + inset.top, width: size, height: mid }
                : { x: x + width - at - size, y: y + inset.top, width: size, height: mid };
        boxes.push(
          band.folded
            ? { ref, edge, mode, rect, size, content, folded: true }
            : { ref, edge, mode, rect, size, content },
        );
        inset[edge] += size;
      }
    }
    return inset.top || inset.right || inset.bottom || inset.left ? inset : NoInsets;
  };
  const push = stack('push', base);
  const over = stack('over', insetRect(base, push));
  return { push, over, boxes };
}

/** `r` less `i` from each edge, never negative; `r` itself when nothing is taken. */
export function insetRect(r: Rect, i: Insets): Rect {
  if (i === NoInsets || (!i.top && !i.right && !i.bottom && !i.left)) return r;
  const x = r.x + Math.min(i.left, r.width);
  const y = r.y + Math.min(i.top, r.height);
  return {
    x,
    y,
    width: Math.max(0, r.width - (x - r.x) - i.right),
    height: Math.max(0, r.height - (y - r.y) - i.bottom),
  };
}

/** Two geometries that lay the bands alike (the same boxes in the same order). */
export function sameBands(a: BandGeometry, b: BandGeometry): boolean {
  if (a === b) return true;
  if (a.boxes.length !== b.boxes.length) return false;
  for (let i = 0; i < a.boxes.length; i++) {
    const p = a.boxes[i];
    const q = b.boxes[i];
    if (p.ref !== q.ref || p.mode !== q.mode || p.edge !== q.edge || p.content !== q.content || p.folded !== q.folded)
      return false;
    const r = p.rect;
    const t = q.rect;
    if (r.x !== t.x || r.y !== t.y || r.width !== t.width || r.height !== t.height) return false;
  }
  return true;
}

/** What the bands' states are, as the free rectangle computes them (`free-rect.ts`). */
export interface BandStates {
  /** Where the bands lie. */
  readonly geometry: ReadonlyState<BandGeometry>;
  /** The part of the main area no docked part covers (the bands lie in it). */
  readonly docked: ReadonlyState<Rect>;
  /** What the docked parts cover of each edge of the main area (`docked`'s distance from them). */
  readonly dockedInsets: ReadonlyState<Insets>;
  /** What each band's content measures (the view's input), by ref. */
  readonly content: ReadonlyState<ReadonlyMap<ViewRef, number>>;
  setContent(ref: ViewRef, px: number | undefined): void;
}

/** How the model writes a band's change: through its one layout write, under the rules of who acts (`ActOptions`). */
export type BandWrite = (options: ActOptions | undefined, op: (l: ShellLayout) => ShellLayout) => void;

/**
 * The bands of a shell (shell §2.1, Bands), a collaborator of `ShellModel`: reads its layout and views, writes through
 * its one layout write. Placing a band is `place(ref, 'band', edge)` (`placements.ts`); what a band keeps (its mode,
 * its order at its edge, its size, its fold) is here.
 */
export class ShellBands {
  readonly #shell: ShellModel;
  readonly #write: BandWrite;
  readonly #states: BandStates;

  readonly #maxShare: number;
  /** The corner the folded bands' buttons stack in (`ShellOptions.band.foldTo`, default the top right). */
  readonly foldTo: ContentCorner | 'app';

  constructor(shell: ShellModel, states: BandStates, write: BandWrite, options: BandOptions = {}) {
    this.#shell = shell;
    this.#states = states;
    this.#write = write;
    this.#maxShare = options.maxShare ?? BandMaxShare;
    this.foldTo = options.foldTo ?? 'top-right';
    this.maxOpen = stateOf<MaxOpen>(options.maxOpen, NoCap);
  }

  /** Where the bands lie (their boxes in the main area's px; what they take of its edges). */
  get geometry(): ReadonlyState<BandGeometry> {
    return this.#states.geometry;
  }

  /** The part of the main area no docked part covers (`free` before the bands: they lie in it). */
  get docked(): ReadonlyState<Rect> {
    return this.#states.docked;
  }

  /** What the docked parts cover of each edge of the main area (the shell's layers keep to it). */
  get dockedInsets(): ReadonlyState<Insets> {
    return this.#states.dockedInsets;
  }

  /** What a band's content measures across its edge (px; the view's input, as it measures; undefined: forgotten). */
  setContent(ref: ViewRef, px: number | undefined): void {
    this.#states.setContent(ref, px === undefined ? undefined : Math.max(0, Math.ceil(px)));
  }

  /** The box of `ref`'s band, while it shows (not hidden, not folded; folded to its header line, that line's). */
  boxOf(ref: ViewRef): BandBox | undefined {
    return this.#states.geometry.value.boxes.find((b) => b.ref === ref);
  }

  /** The bands in their stacking order (at one edge, the first nearest the edge). */
  get list(): readonly BandNode[] {
    return bandsOf(this.#shell.layout.value);
  }

  /** The band `ref` lies in, if any (shown or hidden there). */
  of(ref: ViewRef): BandNode | undefined {
    return bandOf(this.#shell.layout.value, ref);
  }

  /** Over the content or pushing it: the person's choice, else the view's (`band.mode`), else over. */
  modeOf(ref: ViewRef): BandMode {
    return this.of(ref)?.mode ?? this.#shell.view(ref)?.band?.mode ?? 'over';
  }

  /** Whether the person may change where `ref` lies (not locked, a view they may move); the app always may. */
  #mayMove(ref: ViewRef, options: ActOptions | undefined): boolean {
    return options?.by !== 'person' || this.#shell.mayMove(ref);
  }

  /** Over the content or pushing it (its menu's choice); kept with the layout. */
  setMode(ref: ViewRef, mode: BandMode, options?: ActOptions): void {
    if (!this.of(ref) || !this.#mayMove(ref, options)) return;
    this.#write(options, (l) => setBand(l, ref, { mode }));
  }

  /** The least `ref`'s band takes across its edge: one line, or its header's line. */
  minOf(ref: ViewRef): number {
    return this.#shell.view(ref)?.band?.header ? Math.max(MinBandSize, BandHeaderSize) : MinBandSize;
  }

  /** The most `ref`'s band takes across its edge now (`maxShare` of the main area along it). */
  capOf(ref: ViewRef): number {
    const b = this.of(ref);
    return b ? bandCap(b.edge, this.#shell.area.value, this.#maxShare) : MinBandSize;
  }

  /**
   * A size the person keeps (a drag on its inner edge, its keys): from one line (`MinBandSize`) up to its cap; kept
   * with the layout, so its content growing no longer grows it. The person's not while locked.
   */
  setSize(ref: ViewRef, px: number, options?: ActOptions): void {
    if (!this.of(ref) || (options?.by === 'person' && this.#shell.locked.value)) return;
    const size = Math.round(Math.max(this.minOf(ref), Math.min(this.capOf(ref), px)));
    this.#write(options, (l) => setBand(l, ref, { size }));
  }

  /**
   * Fits it to its content again (a double-click on its inner edge): a view that fits itself does (`setFitter`), else
   * the kept size is forgotten and it takes its content's extent. The person's not while locked.
   */
  fit(ref: ViewRef, options?: ActOptions): void {
    const b = this.of(ref);
    if (!b || (options?.by === 'person' && this.#shell.locked.value)) return;
    if (this.#shell.fit(b.id, undefined, options)) return;
    this.#write(options, (l) => setBand(l, ref, { size: undefined }));
  }

  /**
   * Folds it (it takes no room, its button waits in the corner stack) or unfolds it; a visibility act, the person's
   * while locked too (docking L1), one undo step when theirs.
   */
  fold(ref: ViewRef, folded: boolean, options?: ActOptions): void {
    if (!this.of(ref)) return;
    this.#write(options, (l) => setBand(l, ref, { folded: folded ? true : undefined }));
  }

  /**
   * The folded bands that show (not hidden, not absent), in their order: their buttons in the corner stack. A band with
   * a header folds to its header line, never to a button.
   */
  folded(l: ShellLayout = this.#shell.layout.value): readonly ViewRef[] {
    return bandsOf(l).flatMap((b) =>
      b.folded && this.#shell.shows(b.views[0]) && !this.#shell.view(b.views[0])?.band?.header ? [b.views[0]] : [],
    );
  }

  /** Whether two bands stack together (shell §2.1, Bands: pushing bands lie nearer the edge than those over it). */
  #peers = (a: BandNode, b: BandNode) => this.modeOf(a.views[0]) === this.modeOf(b.views[0]);

  /** Whether `ref`'s band is the nearest its edge among the bands of its mode (none of them before it there). */
  nearest(ref: ViewRef): boolean {
    const b = this.of(ref);
    return !b || this.list.find((x) => x.edge === b.edge && this.#peers(x, b)) === b;
  }

  /** One step nearer its edge (before the band of its mode before it there); nothing when it is the nearest. */
  nearer(ref: ViewRef, options?: ActOptions): void {
    if (!this.of(ref) || !this.#mayMove(ref, options)) return;
    this.#write(options, (l) => bandNearer(l, ref, this.#peers));
  }

  /** The most bands open at each edge (`ShellOptions.band.maxOpen`; none: no cap). */
  readonly maxOpen: ReadonlyState<MaxOpen>;
}

/**
 * A cap per edge (shell §2.1, A cap per edge), the model's own (never on its public surface): it keeps the session's
 * order of opening, caps every layout write (`capped`) and says which bands a call folded (`collectFolds`). A lower cap,
 * or a band whose view comes back, folds the oldest at once (a write only when one folds).
 *
 * @internal
 */
export class BandCap {
  readonly #shell: ShellModel;
  readonly #cap: ReadonlyState<MaxOpen>;
  /** The open bands (`ref@edge`) in the session's order of opening, the oldest first. */
  #opened: string[] = [];
  /** The bands the cap folded while `collectFolds` runs. */
  #collected: ViewRef[] | undefined;

  constructor(shell: ShellModel, cap: ReadonlyState<MaxOpen>, write: BandWrite) {
    this.#shell = shell;
    this.#cap = cap;
    const recap = () => {
      const l = shell.layout.value;
      if (this.#over(l).length) write(undefined, (x) => x);
    };
    listen(cap, recap);
    listen(shell.absent, recap);
  }

  /** The open bands of `l` (`ref@edge`) in the order they opened, the ones newly open last (in their order). */
  #track(l: ShellLayout): string[] {
    const absent = this.#shell.absent.value;
    const now = bandsOf(l).flatMap((b) => {
      const ref = b.views[0];
      const open = !b.folded && !!this.#shell.view(ref) && !absent.has(viewIdOf(ref)) && !l.hidden.includes(ref);
      return open ? [`${ref}@${b.edge}`] : [];
    });
    // a band moved to another edge is opened there anew
    const kept = this.#opened.filter((k) => now.includes(k));
    this.#opened = [...kept, ...now.filter((k) => !kept.includes(k))];
    return this.#opened;
  }

  /** The bands (`ref@edge`) `l` shows past each edge's cap, the oldest first; none without a cap. */
  #over(l: ShellLayout): string[] {
    const cap = this.#cap.value;
    const edges = (['top', 'bottom', 'left', 'right'] as const).filter((e) => cap[e] !== undefined);
    if (!edges.length) return [];
    const opened = this.#track(l);
    return edges.flatMap((edge) => {
      const here = opened.filter((k) => k.endsWith(`@${edge}`));
      return here.slice(0, Math.max(0, here.length - Math.max(1, Math.floor(cap[edge]!))));
    });
  }

  /** `l` with the cap kept (every layout write passes here): the bands past an edge's cap there opened first folded. */
  capped(l: ShellLayout): ShellLayout {
    const over = this.#over(l);
    if (!over.length) {
      this.#track(l);
      return l;
    }
    let next = l;
    for (const k of over) {
      const ref = k.slice(0, k.lastIndexOf('@'));
      next = setBand(next, ref, { folded: true });
      this.#collected?.push(ref);
    }
    this.#opened = this.#opened.filter((k) => !over.includes(k));
    return next;
  }

  /** Runs `fn`, returning what it returns and the bands the cap folded meanwhile (`place`'s `folded`). */
  collectFolds<T>(fn: () => T): [T, readonly ViewRef[]] {
    const outer = this.#collected;
    const mine: ViewRef[] = [];
    this.#collected = mine;
    try {
      return [fn(), mine];
    } finally {
      this.#collected = outer;
      outer?.push(...mine);
    }
  }
}

/** The most bands open at each edge (`BandOptions.maxOpen`). */
export type MaxOpen = Readonly<Partial<Record<Side, number>>>;

const NoCap: MaxOpen = Object.freeze({});
