/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bands (shell §2.1, Bands): views laid along an edge, over the content or around the main area's panes (pushing). A band
// is a group of one view in the main area's `bands` (`BandNode`: its edge, its mode, its kept size, whether folded), so
// it is saved with the layout and moved by the one move (`DockTarget` `band`). DOM-free; the view draws them
// (`band-view.tsx`).

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  BandMaxShare,
  bandNearer,
  bandOf,
  type BandMode,
  type BandNode,
  bandsOf,
  DefaultBandSize,
  findView,
  MinBandSize,
  type Rect,
  type ShellLayout,
  type Side,
  setBand,
  type ViewRef,
  type LayoutNode,
  type MainNode,
  mainNode,
  moveView,
} from './layout.js';
import { contentRectOf, NoFreeInsets, regionInsets, sameInsets } from './free-rect.js';
import { insetRect, NoInsets, type PartInsets } from './part-insets.js';
import type { ShellModel } from './shell-model.js';
import type { PartHost, PartModel } from './shell-part.js';
import { bandEdges } from './view-placement.js';
import { bandPlace } from './view-places.js';
import {
  type ActOptions,
  type BandOptions,
  type ContentCorner,
  type Insets,
  regionSizeOf,
  ruledByPerson,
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

/** What a band's fold and menu take at most (px): two 24 px buttons along the band, one across. */
const Chrome = { along: 48, across: 24 };

/** A pane's header (px, `--msui-header`). */
const PaneHeader = 32;

/** The corner of the content a band's fold and menu lie at, past its inner edge at its end (right across, bottom upright). */
const ChromeCorner: Record<Side, ContentCorner> = {
  top: 'top-right',
  bottom: 'bottom-right',
  left: 'bottom-left',
  right: 'bottom-right',
};

/**
 * Whether a band's fold and menu keep room at its own end (shell §2.1, Little chrome): past its inner edge there lies
 * another band, whose content they would cover, or a pane's header (a pushing band's end may lie over any pane).
 */
export function chromeInside(shell: ShellModel, b: BandBox): boolean {
  const { x, y, width, height } = b.rect;
  const end = shell.view(b.ref)?.band?.end ?? 0;
  const upright = b.edge === 'left' || b.edge === 'right';
  const w = upright ? Chrome.across : Chrome.along;
  const h = upright ? Chrome.along : Chrome.across;
  const left = b.edge === 'left' ? x + width : b.edge === 'right' ? x - w : x + width - end - w;
  const top = b.edge === 'top' ? y + height : b.edge === 'bottom' ? y - h : y + height - end - h;
  const under = (r: Rect, tall = r.height) =>
    r.x < left + w && left < r.x + r.width && r.y < top + h && top < r.y + Math.min(tall, r.height);
  for (const o of shell.bands.geometry.value.boxes) if (o.ref !== b.ref && under(o.rect)) return true;
  for (const [pane, r] of shell.paneRects.value) if (hasHeader(shell, pane) && under(r, PaneHeader)) return true;
  return false;
}

/** Whether a pane has a header: not the content, nor a canvas alone in its pane (shell §2.1, Canvas views). */
function hasHeader(shell: ShellModel, pane: 'content' | ViewRef): boolean {
  if (pane === 'content') return false;
  return !shell.view(pane)?.canvas || (findView(shell.layout.value, pane)?.group.views.length ?? 0) > 1;
}

/** How far the folded bands' stack lies further in from its corner (px): past the fold and menu of an open band there. */
export function stackShift(shell: ShellModel, corner: ContentCorner): { x: number; y: number } {
  let x = 0;
  let y = 0;
  for (const b of shell.bands.geometry.value.boxes) {
    if (shell.view(b.ref)?.band?.header || ChromeCorner[b.edge] !== corner || chromeInside(shell, b)) continue;
    if (b.edge === 'left' || b.edge === 'right') x = Chrome.across;
    else y = Chrome.across;
  }
  return { x, y };
}

/**
 * Where the bands lie (shell §2.1, Bands): what the pushing bands take of each edge of the main area less the docked
 * parts (the frame around the region's panes), what the bands over the content take of its pane, and each band's box.
 */
export interface BandGeometry extends PartInsets {
  readonly boxes: readonly BandBox[];
}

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
 * The bands' boxes (shell §2.1, Bands), from `base` (the main area less the docked parts) and what the panes `beside`
 * the content take of it: the bands that show (registered, not absent, not hidden, not folded), each its kept size or its content's (and its header's
 * line), at most its cap; a folded band with a header its header line alone.
 * Pushing bands first, from `base`'s edges inward (the frame around every pane), then the bands over the content from its
 * pane's edges; at an edge in their order; top and bottom the whole width, the sides the height between.
 */
export function bandGeometry(base: Rect, beside: Insets, area: Area, l: ShellLayout, src: BandSources): BandGeometry {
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
  const over = stack('over', contentRectOf(insetRect(base, push), beside));
  return { push, over, boxes };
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

const NoBandList: readonly never[] = Object.freeze([]);
const sameContent = (a: ReadonlyMap<ViewRef, number>, b: ReadonlyMap<ViewRef, number>) => a === b;

/** Where the bands lie as states (shell §2.1, Bands), from the part of the main area no docked part covers. */
class BandStates {
  /** Where the bands lie. */
  readonly geometry: ReadonlyState<BandGeometry>;
  readonly docked: ReadonlyState<Rect>;
  /** What each band's content measures (the view's input), by ref. */
  readonly content = new State<ReadonlyMap<ViewRef, number>>(new Map(), sameContent);

  constructor(host: PartHost, maxShare: number) {
    const { docked, groupShows } = host;
    const { layout, maximized, views, absent, area } = host.shell;
    this.docked = docked;
    const alone = derive(maximized, (m) => !!m && m !== 'content');
    // The bands' list and the hidden views kept while unchanged (a splitter's frame writes neither), the panes beside the
    // content read only while there are bands: a layout write that moves no band computes no geometry (0 B), a window's
    // move asks no view whether it shows. Under a `replace` the content is away (paused under the view): no band shows.
    const bands = derive(layout, (l) => mainNode(l).bands ?? NoBandList);
    const hidden = derive(layout, (l) => l.hidden);
    const beside = derive(
      [layout, views, absent],
      (l) => (bands.value.length ? regionInsets(l, groupShows) : NoFreeInsets),
      sameInsets,
    );
    // where they lie followed only while there are bands and the content shows
    const base = derive([docked, alone, bands], (d, a, list) => (a || !list.length ? undefined : d));
    this.geometry = derive(
      [base, beside, bands, hidden, area, views, absent, this.content],
      (d, s, _b, _h, a, v, gone, m) =>
        d ? bandGeometry(d, s, a, layout.value, { views: v, absent: gone, content: m, maxShare }) : NoBands,
      sameBands,
    );
  }

  /** What a band's content measures (the view's input), or forgotten. */
  setContent(ref: ViewRef, px: number | undefined): void {
    const now = this.content.value;
    if (now.get(ref) === px) return;
    const next = new Map(now);
    if (px === undefined) next.delete(ref);
    else next.set(ref, px);
    this.content.set(next);
  }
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

  constructor(host: PartHost, options: BandOptions = {}) {
    this.#shell = host.shell;
    this.#write = host.edit;
    this.#maxShare = options.maxShare ?? BandMaxShare;
    this.#states = new BandStates(host, this.#maxShare);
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
    return !ruledByPerson(options) || this.#shell.mayMove(ref);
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
    if (!this.of(ref) || (ruledByPerson(options) && this.#shell.locked.value)) return;
    const size = Math.round(Math.max(this.minOf(ref), Math.min(this.capOf(ref), px)));
    this.#write(options, (l) => setBand(l, ref, { size }));
  }

  /**
   * Fits it to its content again (a double-click on its inner edge): a view that fits itself does (`setFitter`), else
   * the kept size is forgotten and it takes its content's extent. The person's not while locked.
   */
  fit(ref: ViewRef, options?: ActOptions): void {
    const b = this.of(ref);
    if (!b || (ruledByPerson(options) && this.#shell.locked.value)) return;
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
  /**
   * The open bands in the session's order of opening, the oldest first: their refs and edges as parallel arrays,
   * compared in place on every layout write (a splitter's frame allocates nothing while the open bands stay).
   */
  #refs: ViewRef[] = [];
  #edges: Side[] = [];
  /** The cap `#over` last found nothing past for the open bands as they are (none: compute again). */
  #settled: MaxOpen | undefined;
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

  /** Whether `b` shows in `l`: unfolded, its view registered, not flagged off, not hidden. */
  #open(l: ShellLayout, b: BandNode, absent: ReadonlySet<string>): boolean {
    const ref = b.views[0];
    return !b.folded && !!this.#shell.view(ref) && !absent.has(viewIdOf(ref)) && !l.hidden.includes(ref);
  }

  /** Whether `ref` at `edge` is among the open bands kept. */
  #has(ref: ViewRef, edge: Side): boolean {
    const refs = this.#refs;
    for (let i = 0; i < refs.length; i++) if (refs[i] === ref && this.#edges[i] === edge) return true;
    return false;
  }

  /**
   * The open bands of `l` kept in the order they opened, the ones newly open last (in their order); whether they
   * changed. Unchanged, nothing is allocated.
   */
  #track(l: ShellLayout): boolean {
    const bands = openBandsOf(l);
    if (!bands.length && !this.#refs.length) return false;
    const absent = this.#shell.absent.value;
    let n = 0;
    let same = true;
    for (const b of bands) {
      if (!this.#open(l, b, absent)) continue;
      n++;
      if (same && !this.#has(b.views[0], b.edge)) same = false;
    }
    if (same && n === this.#refs.length) return false;
    // a band moved to another edge is opened there anew
    const now = bands.filter((b) => this.#open(l, b, absent));
    const refs: ViewRef[] = [];
    const edges: Side[] = [];
    for (let i = 0; i < this.#refs.length; i++) {
      if (!now.some((b) => b.views[0] === this.#refs[i] && b.edge === this.#edges[i])) continue;
      refs.push(this.#refs[i]);
      edges.push(this.#edges[i]);
    }
    const kept = refs.length;
    for (const b of now) {
      let known = false;
      for (let i = 0; i < kept; i++) if (refs[i] === b.views[0] && edges[i] === b.edge) known = true;
      if (known) continue;
      refs.push(b.views[0]);
      edges.push(b.edge);
    }
    this.#refs = refs;
    this.#edges = edges;
    return true;
  }

  /**
   * The open bands (their indices in the order of opening) `l` shows past each edge's cap, edge by edge (top, bottom,
   * left, right), the oldest first; none without a cap. The open bands and the cap as at the last run that found none:
   * none, nothing allocated.
   */
  #over(l: ShellLayout): readonly number[] {
    const cap = this.#cap.value;
    if (!this.#track(l) && cap === this.#settled) return NoneOver;
    const over: number[] = [];
    for (const edge of CapEdges) {
      const most = cap[edge];
      if (most === undefined) continue;
      const here: number[] = [];
      for (let i = 0; i < this.#edges.length; i++) if (this.#edges[i] === edge) here.push(i);
      over.push(...here.slice(0, Math.max(0, here.length - Math.max(1, Math.floor(most)))));
    }
    this.#settled = over.length ? undefined : cap;
    return over;
  }

  /** `l` with the cap kept (every layout write passes here): the bands past an edge's cap there opened first folded. */
  capped(l: ShellLayout): ShellLayout {
    const over = this.#over(l);
    if (!over.length) return l;
    let next = l;
    for (const i of over) {
      const ref = this.#refs[i];
      next = setBand(next, ref, { folded: true });
      this.#collected?.push(ref);
    }
    this.#refs = this.#refs.filter((_, i) => !over.includes(i));
    this.#edges = this.#edges.filter((_, i) => !over.includes(i));
    // what is left is within the cap
    this.#settled = this.#cap.value;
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

/**
 * The bands of `l`'s main area (`bandsOf`'s), found by walking its tree: every write passes a layout not yet fitted,
 * whose index (`layoutIndex`) only this would build (a splitter's frame allocates nothing here).
 */
function openBandsOf(l: ShellLayout): readonly BandNode[] {
  return mainIn(l.root)?.bands ?? NoneBands;
}

/** The first main node of a tree, as the layout's index finds it (not one inside another). */
function mainIn(n: LayoutNode): MainNode | undefined {
  if (n.kind === 'main') return n;
  if (n.kind !== 'split') return undefined;
  for (let i = 0; i < n.children.length; i++) {
    const m = mainIn(n.children[i]);
    if (m) return m;
  }
  return undefined;
}

const NoneBands: readonly BandNode[] = Object.freeze([]);

/** The edges a cap is read at, in the order `#over` folds them. */
const CapEdges = ['top', 'bottom', 'left', 'right'] as const;

const NoneOver: readonly number[] = Object.freeze([]);

/** The bands' model as the shell has it (`bandsModel`): the public `ShellBands`, and what `place` says of the cap. */
export interface BandsModel extends PartModel {
  readonly api: ShellBands;
  /** Runs `fn`, returning what it returns and the bands the cap folded meanwhile (`BandCap.collectFolds`). */
  collectFolds<T>(fn: () => T): [T, readonly ViewRef[]];
}

/** The bands' part's model (shell §2.2): `ShellModel.bands`, the home `band`. */
export function bandsModel(host: PartHost): BandsModel {
  const api = new ShellBands(host, host.options.band);
  const cap = new BandCap(host.shell, api.maxOpen, host.edit);
  return {
    api,
    // a cap per edge (shell §2.1): kept by every write
    fit: (l) => cap.capped(l),
    insets: api.geometry,
    homes: {
      band: {
        place: (l, ref, def) => moveView(l, ref, { kind: 'band', ...bandPlace(l, ref, bandEdges(def)) }),
      },
    },
    collectFolds: (fn) => cap.collectFolds(fn),
  };
}
