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
}

/** Where one band lies, in the main area's px. */
export interface BandBox {
  readonly rect: Rect;
  /** Its size across its edge (a height at the top or the bottom). */
  readonly size: number;
}

export interface BandsLayout {
  readonly area: { readonly width: number; readonly height: number };
  /** The canvas's box (the stage). */
  readonly box: Rect;
  /** The part of the box no band covers (D1's free rectangle). */
  readonly free: Rect;
  readonly bands: Readonly<Record<string, BandBox>>;
}

export type BandDef = Omit<BandData, 'where' | 'edges' | 'refuse'> & {
  readonly edges?: readonly Edge[];
  readonly refuse?: string;
  readonly where?: 'band' | 'off';
};

export type MoveResult = { readonly ok: true } | { readonly ok: false; readonly reason: string };

/** The main area before it is measured (headless). */
export const DefaultArea = { width: 560, height: 380 };

export class BandsModel {
  readonly #bands: State<readonly BandData[]>;
  readonly #area = new State(DefaultArea, (a, b) => a.width === b.width && a.height === b.height);
  /** The bands, in their stacking order: at one edge, the first is nearest the edge. */
  readonly bands: ReadonlyState<readonly BandData[]>;
  readonly area: ReadonlyState<{ readonly width: number; readonly height: number }>;
  readonly layout: ReadonlyState<BandsLayout>;

  constructor(defs: readonly BandDef[]) {
    this.#bands = new State<readonly BandData[]>(
      defs.map((d) => ({ edges: ['top', 'bottom'], refuse: '', where: 'band', ...d }) as BandData),
    );
    this.bands = this.#bands;
    this.area = this.#area;
    this.layout = derive([this.#bands, this.#area], (bands, area) => this.#layout(bands, area));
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
  sizeOf(b: BandData, _area: { width: number; height: number }): number {
    return b.content;
  }

  #layout(bands: readonly BandData[], area: { width: number; height: number }): BandsLayout {
    const box: Rect = { x: 0, y: 0, width: area.width, height: area.height };
    const out: Record<string, BandBox> = {};
    // Over the content: each edge's stack from the box's edge inward; across bands take the box's width, upright ones
    // the height between the across stacks (the choice the mock makes for the corners).
    const inset = { top: 0, right: 0, bottom: 0, left: 0 };
    const placed = bands.filter((b) => b.where === 'band');
    for (const edge of ['top', 'bottom', 'left', 'right'] as const) {
      for (const b of placed.filter((x) => x.edge === edge)) {
        const size = this.sizeOf(b, area);
        const at = inset[edge];
        const rect: Rect =
          edge === 'top'
            ? { x: box.x, y: box.y + at, width: box.width, height: size }
            : edge === 'bottom'
              ? { x: box.x, y: box.y + box.height - at - size, width: box.width, height: size }
              : edge === 'left'
                ? { x: box.x + at, y: box.y + inset.top, width: size, height: box.height - inset.top - inset.bottom }
                : {
                    x: box.x + box.width - at - size,
                    y: box.y + inset.top,
                    width: size,
                    height: box.height - inset.top - inset.bottom,
                  };
        out[b.id] = { rect, size };
        inset[edge] += size;
      }
    }
    const free: Rect = {
      x: box.x + inset.left,
      y: box.y + inset.top,
      width: Math.max(0, box.width - inset.left - inset.right),
      height: Math.max(0, box.height - inset.top - inset.bottom),
    };
    return { area, box, free, bands: out };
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
      edge: 'top',
      content: TrackFit(2),
      refuse: 'The track reads across: the top or the bottom',
      ...over?.track,
    },
    {
      id: 'scale',
      title: 'Scale',
      edge: 'bottom',
      content: 30,
      edges: ['top', 'bottom', 'left', 'right'],
      ...over?.scale,
    },
    {
      id: 'colourBar',
      title: 'Colour bar',
      edge: 'right',
      content: 56,
      edges: ['left', 'right'],
      refuse: 'A colour bar stands upright: the left or the right',
      ...over?.colourBar,
    },
  ];
}
