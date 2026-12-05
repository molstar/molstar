/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';

// The mock's stand-in for the shell's part of a band (shell draft D10): which bands lie at which edge, in what order,
// over the content or pushing it, and what that leaves of the main area (the canvas's box, the free rectangle). DOM-free:
// the twin drives it as the views do. The built `band` placement replaces it.

export type Edge = 'top' | 'bottom' | 'left' | 'right';
export const Edges: readonly Edge[] = ['top', 'bottom', 'left', 'right'];
export const EdgeWords: Record<Edge, string> = {
  top: 'the top',
  bottom: 'the bottom',
  left: 'the left',
  right: 'the right',
};

/** Across: a band at the top or the bottom (its size is a height); else upright (a width). */
export const across = (e: Edge) => e === 'top' || e === 'bottom';

export interface Rect {
  readonly x: number;
  readonly y: number;
  readonly width: number;
  readonly height: number;
}

export interface Insets {
  readonly top: number;
  readonly right: number;
  readonly bottom: number;
  readonly left: number;
}

/** One band as the model keeps it (immutable: every change writes a new list). */
export interface BandData {
  readonly id: string;
  readonly title: string;
  readonly edge: Edge;
  /** The edges it may lie at (D10's `placements.edges`, default top and bottom). */
  readonly edges: readonly Edge[];
  /** Why it refuses the other edges (the app's words). */
  readonly refuse: string;
  /** `band`: laid along its edge; `off`: removed (Put back brings it to its edge) or not placed yet (a side panel's tab). */
  readonly where: 'band' | 'off';
  /** What its content measures across its edge (px: the fitter's answer, `setFitter`). */
  readonly content: number;
  /** `over`: on the content, insetting the free rectangle; `push`: a pane at that edge, the canvas's box shrinking. */
  readonly mode: Mode;
  /** A size the person set by a drag on its inner edge (kept with the layout); undefined: it fits its content. */
  readonly kept?: number;
  /**
   * Folded: it takes no room (the content keeps its size and the free rectangle is not inset); one icon button at its
   * edge brings it back, never gone (the authors at gate 0b: "it's still taking vertical space").
   */
  readonly folded?: boolean;
  /** Its icon (a view's `icon`): what its button shows while folded. */
  readonly icon?: string;
}

export type Mode = 'over' | 'push';

/** Where one band lies, in the main area's px. */
export interface BandBox {
  readonly rect: Rect;
  /** Its size across its edge (a height at the top or the bottom). */
  readonly size: number;
}

/** A corner of the free rectangle: where a stack of chrome sits (the stage's corner stacks, shell draft D6). */
export type Corner = 'top-left' | 'top-right' | 'bottom-left' | 'bottom-right';

export interface BandsLayout {
  readonly area: { readonly width: number; readonly height: number };
  /** The canvas's box (the stage). */
  readonly box: Rect;
  /** The part of the box no band covers (D1's free rectangle). */
  readonly free: Rect;
  readonly bands: Readonly<Record<string, BandBox>>;
}

export type BandDef = Omit<BandData, 'where' | 'edges' | 'refuse' | 'mode'> & {
  readonly mode?: Mode;
  readonly edges?: readonly Edge[];
  readonly refuse?: string;
  readonly where?: 'band' | 'off';
};

export type MoveResult = { readonly ok: true } | { readonly ok: false; readonly reason: string };

/** The most of the main area a band takes across its edge (D10's `band.maxShare`); past it, it scrolls inside. */
export const MaxShare = 0.4;
/** The least a drag leaves a band (px). */
export const FoldLine = 24;
/** A folded band's button (px). */
export const FoldButton = 24;

/** The main area before it is measured (headless). */
export const DefaultArea = { width: 560, height: 380 };

export class BandsModel {
  readonly #bands: State<readonly BandData[]>;
  readonly #area = new State(DefaultArea, (a, b) => a.width === b.width && a.height === b.height);
  /** The bands, in their stacking order: at one edge, the first is nearest the edge. */
  readonly bands: ReadonlyState<readonly BandData[]>;
  readonly area: ReadonlyState<{ readonly width: number; readonly height: number }>;
  readonly layout: ReadonlyState<BandsLayout>;
  /**
   * Where the folded bands' buttons stack (the app's choice: the stage's corner stack they join, shell draft D10, D6);
   * default the top right.
   */
  readonly foldCorner: State<Corner>;
  /** The folded bands, in their order: the stack's buttons. */
  readonly folded: ReadonlyState<readonly string[]>;

  constructor(defs: readonly BandDef[], options: { foldCorner?: Corner } = {}) {
    this.#bands = new State<readonly BandData[]>(
      defs.map((d) => ({ edges: ['top', 'bottom'], refuse: '', where: 'band', mode: 'over', ...d }) as BandData),
    );
    this.bands = this.#bands;
    this.area = this.#area;
    this.layout = derive([this.#bands, this.#area], (bands, area) => this.#layout(bands, area));
    this.foldCorner = new State<Corner>(options.foldCorner ?? 'top-right');
    this.folded = derive(
      this.#bands,
      (bs) => bs.filter((b) => b.where === 'band' && b.folded).map((b) => b.id),
      (a, b) => a.length === b.length && a.every((x, i) => x === b[i]),
    );
  }

  band(id: string): BandData {
    const b = this.#bands.value.find((x) => x.id === id);
    if (!b) throw new Error(`no band ${id}`);
    return b;
  }

  /** The main area's size, as measured. */
  setArea(width: number, height: number): void {
    if (width > 0 && height > 0) this.#area.set({ width, height });
  }

  /** Why `id` may not lie at `edge`; undefined when it may. */
  refusal(id: string, edge: Edge): string | undefined {
    const b = this.band(id);
    return b.edges.includes(edge) ? undefined : b.refuse || `Not at ${EdgeWords[edge]}`;
  }

  /** The bands at `edge`, nearest the edge first. */
  at(edge: Edge): readonly BandData[] {
    return this.#bands.value.filter((b) => b.where === 'band' && b.edge === edge);
  }

  /** Lays `id` at `edge`, last in its stack (farthest from the edge); a refused edge changes nothing. */
  move(id: string, edge: Edge): MoveResult {
    const reason = this.refusal(id, edge);
    if (reason) return { ok: false, reason };
    const b = this.band(id);
    if (b.where === 'band' && b.edge === edge) return { ok: true };
    const rest = this.#bands.value.filter((x) => x.id !== id);
    this.#bands.set([...rest, { ...b, edge, where: 'band' }]);
    return { ok: true };
  }

  /** One step nearer its edge (before the band before it at that edge). */
  nearer(id: string): void {
    const b = this.band(id);
    const list = [...this.#bands.value];
    const i = list.indexOf(b);
    for (let j = i - 1; j >= 0; j--) {
      if (list[j].where === 'band' && list[j].edge === b.edge) {
        list.splice(i, 1);
        list.splice(j, 0, b);
        this.#bands.set(list);
        return;
      }
    }
  }

  /** Over the content or pushing it (the band's menu, its switch). */
  setMode(id: string, mode: Mode): void {
    this.#write(id, { mode });
  }

  /** Folds it to one line along its edge, or unfolds it to its size. */
  fold(id: string, folded: boolean): void {
    this.#write(id, { folded });
  }

  /** Removed: off the content; Put back lays it at its edge again. */
  remove(id: string): void {
    this.#write(id, { where: 'off' });
  }

  putBack(id: string): void {
    this.#write(id, { where: 'band' });
  }

  #write(id: string, patch: Partial<BandData>): void {
    this.#bands.set(this.#bands.value.map((b) => (b.id === id ? { ...b, ...patch } : b)));
  }

  /** A band's size across its edge. */
  sizeOf(b: BandData, area: { width: number; height: number }): number {
    if (b.folded) return 0;
    return Math.min(b.kept ?? b.content, this.maxOf(b, area));
  }

  /** The most a band takes: `maxShare` of the main area across its edge. */
  maxOf(b: BandData, area: { width: number; height: number } = this.#area.value): number {
    return Math.floor(MaxShare * (across(b.edge) ? area.height : area.width));
  }

  /** Whether its content is larger than its size (it scrolls inside). */
  scrolls(id: string): boolean {
    const b = this.band(id);
    return b.content > this.sizeOf(b, this.#area.value);
  }

  /** What its content measures across its edge (the fitter's answer: a row added, the content grew). */
  setContent(id: string, px: number): void {
    if (this.band(id).content !== px) this.#write(id, { content: px });
  }

  /** A size set by a drag on its inner edge, kept; within one line and `maxShare`. */
  setKept(id: string, px: number): void {
    const b = this.band(id);
    this.#write(id, { kept: Math.round(Math.max(FoldLine, Math.min(this.maxOf(b), px))) });
  }

  /** Fits its content again (a double-click on its inner edge): the kept size forgotten. */
  fit(id: string): void {
    this.#write(id, { kept: undefined });
  }

  #layout(bands: readonly BandData[], area: { width: number; height: number }): BandsLayout {
    const out: Record<string, BandBox> = {};
    const placed = bands.filter((b) => b.where === 'band' && !b.folded);
    // Pushing: panes from the main area's edges, the canvas's box ending where they begin; then over the content: from
    // the box's edges inward, insetting the free rectangle (the pushing ones are nearest the edge: the mock's choice).
    const whole: Rect = { x: 0, y: 0, width: area.width, height: area.height };
    const box = this.#stack(
      placed.filter((b) => b.mode === 'push'),
      whole,
      area,
      out,
    );
    const free = this.#stack(
      placed.filter((b) => b.mode === 'over'),
      box,
      area,
      out,
    );
    return { area, box, free, bands: out };
  }

  /** Lays `bands` from `within`'s edges inward, each edge's stack in order; returns what is left of `within`. */
  #stack(
    bands: readonly BandData[],
    within: Rect,
    area: { width: number; height: number },
    out: Record<string, BandBox>,
  ): Rect {
    // Across bands take the whole width; upright ones the height between the across stacks (the mock's corners).
    const inset = { top: 0, right: 0, bottom: 0, left: 0 };
    for (const edge of Edges) {
      for (const b of bands.filter((x) => x.edge === edge)) {
        const size = this.sizeOf(b, area);
        const at = inset[edge];
        const { x, y, width, height } = within;
        const mid = height - inset.top - inset.bottom;
        const rect: Rect =
          edge === 'top'
            ? { x, y: y + at, width, height: size }
            : edge === 'bottom'
              ? { x, y: y + height - at - size, width, height: size }
              : edge === 'left'
                ? { x: x + at, y: y + inset.top, width: size, height: mid }
                : { x: x + width - at - size, y: y + inset.top, width: size, height: mid };
        out[b.id] = { rect, size };
        inset[edge] += size;
      }
    }
    return {
      x: within.x + inset.left,
      y: within.y + inset.top,
      width: Math.max(0, within.width - inset.left - inset.right),
      height: Math.max(0, within.height - inset.top - inset.bottom),
    };
  }
}

/** The Track's content across: its ruler (18) and its rows (16 each), 4 of padding. */
export const TrackFit = (rows: number) => 22 + rows * 16;

/** The three stand-ins: a Track (cells under a ruler, across), a Scale (across), a Colour bar (upright). */
export function standInBands(over?: Partial<Record<'track' | 'scale' | 'colourBar', Partial<BandDef>>>): BandDef[] {
  return [
    {
      id: 'track',
      title: 'Track',
      icon: 'chart-gantt',
      edge: 'top',
      content: TrackFit(2),
      refuse: 'The track reads across: the top or the bottom',
      ...over?.track,
    },
    {
      id: 'scale',
      title: 'Scale',
      icon: 'ruler',
      edge: 'bottom',
      content: 30,
      edges: ['top', 'bottom', 'left', 'right'],
      ...over?.scale,
    },
    {
      id: 'colourBar',
      title: 'Colour bar',
      icon: 'palette',
      edge: 'right',
      content: 56,
      edges: ['left', 'right'],
      refuse: 'A colour bar stands upright: the left or the right',
      ...over?.colourBar,
    },
  ];
}
