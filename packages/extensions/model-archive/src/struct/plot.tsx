/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The PAE plot on Struct* (the package's `_spec`, Viewer part, The plot), ported from the package's `pae/plot.tsx`: the
// heat map (aligned residue down, scored across, a pixel a cell scaled crisply) with its diagonal; over it an SVG in
// the matrix's coordinates for the chains' boundaries, the crosshair, and a dragged box in two tones (its outline and
// its aligned range on the left axis and the diagonal, its scored range on the top axis and the diagonal, in the marks'
// tones) with handles at its corners
// and edges' middles and its ✕ by a corner, never over a handle (`OverlayButton`). The axes by chain letter (numbers every 20, a
// longer tick where a chain starts, none crowding a chain's start), chain bands for a complex, the pLDDT strips
// (`strips`), the ticked scale in Å; under the scale the pair line and the box's summary (✕, Select), so nothing above
// the plot moves. Keys in the focused plot: arrows move a cell cursor, Shift+arrows grow a box from it, Enter selects the
// pair, Escape ends a drag, then clears the box. Pointer input is handled once a frame (EC-225); the box's hit test is
// the spec's (Viewer part, Gestures are commands).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button, OverlayButton } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { bind, drag, frames, on, onCleanup, Show } from '@molstar/ui/dom';
import {
  type PaeMatrix,
  PaeColorStyles,
  paeBoxMean,
  paeCellAt,
  paeChains,
  paeImage,
  paeRangeLabel,
  paeValue,
} from '../pae/data.js';
import { PlddtBands, plddtColor } from '../quality-assessment/plddt-bands.js';

/** A box of cells: aligned rows `i0`–`i1`, scored columns `j0`–`j1` (all in, ordered). */
export interface PaeBox {
  readonly i0: number;
  readonly i1: number;
  readonly j0: number;
  readonly j1: number;
}

export type PaeCell = { readonly i: number; readonly j: number };

/**
 * The box's tones (the marks' two: aligned primary, scored secondary), as the 3D view and the band draw them: the
 * pane's, read from the look's mark tones (`paeTones`), never fixed here.
 */
export interface PaeTones {
  readonly aligned: string;
  readonly scored: string;
}

export interface PaePlotProps {
  readonly matrix: PaeMatrix;
  /** The pLDDT strips along both axes (`pae.set-strips`). */
  readonly strips: ReadonlyState<boolean>;
  /** The box's two tones (its outline and handles, the axes' bars, the summary's swatches). */
  readonly tones: ReadonlyState<PaeTones>;
  onStrips?(on: boolean): void;
  /** Where the cell cursor goes (the atom menu's residue): moved at each new value. */
  readonly cursor?: ReadonlyState<PaeCell | undefined>;
  /** The cell under the pointer or the cursor; undefined: none (called only when the cell changes). */
  onHover?(cell: PaeCell | undefined): void;
  /** A click on a cell, or Enter on the cursor's (aligned `i`, scored `j`), while no box is shown. */
  onPick?(cell: PaeCell): void;
  /** The box drawn, moved or resized; undefined: cleared. */
  onBox?(box: PaeBox | undefined): void;
  /** The box's Select: both its ranges. */
  onSelectBox?(box: PaeBox): void;
}

const Muted = 'color: var(--msui-text-muted); font-size: var(--msui-text-xs)';
const Tick = 'position: absolute; color: var(--msui-text-subtle); font-size: 10px; line-height: 1; white-space: nowrap';
const Svg = 'http://www.w3.org/2000/svg';
/** A dark rim under the box's lines: they read on the plot's light cells too. */
const Halo = 'filter: drop-shadow(0 0 1px rgba(0, 0, 0, 0.55))';
const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;

function svg<K extends keyof SVGElementTagNameMap>(tag: K, attrs: Record<string, string | number>) {
  const el = document.createElementNS(Svg, tag);
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
  return el;
}
const setAttrs = (el: Element, attrs: Record<string, string | number>) => {
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
};
const shown = (el: Element, on: boolean) => el.setAttribute('visibility', on ? 'visible' : 'hidden');

/** "A 12 · B 40 · 3.2 Å": the aligned residue, the scored one, the error (the pane's pair line). */
export function pairLine(m: PaeMatrix, c: PaeCell): string {
  const a = m.residues[c.i];
  const b = m.residues[c.j];
  const v = paeValue(m, c.i, c.j);
  return `${a.chain} ${a.seq}${a.insCode} · ${b.chain} ${b.seq}${b.insCode} · ${Number.isNaN(v) ? 'no value' : `${v.toFixed(1)} Å`}`;
}

/** The axis's ticks: a residue number every 20 (labelled where there is room), and each chain's start (longer). */
export function axisTicks(m: PaeMatrix): { at: number; label?: string; start?: boolean }[] {
  const out: { at: number; label?: string; start?: boolean }[] = [];
  // labels about six over the axis, on multiples of 20
  const labelEvery = 20 * Math.max(1, Math.ceil(m.size / 6 / 20));
  // a number keeps a label's width (a twelfth of the axis) from every chain's start, its own and the next one's: a
  // chain's letter and the last number of the chain before it drew over each other ("800" over "B": "80B0")
  const room = Math.max(3, m.size / 12);
  // a chain with no number so (a short chain in a big complex, or none on a multiple of `labelEvery`) keeps its first
  // multiple of 20 where half that room fits (a label centred between two letters needs its half and theirs)
  const half = Math.max(3, room / 2);
  const roomy = (k: number, c: { from: number; to: number }, r: number) =>
    k - c.from >= r && (c.to >= m.size || c.to - k >= r);
  for (const c of paeChains(m)) {
    out.push({ at: c.from, start: true });
    const first = out.length;
    let labelled = false;
    for (let k = c.from + 1; k < c.to; k++) {
      const seq = m.residues[k].seq;
      if (seq % 20 !== 0) continue;
      const label = seq % labelEvery === 0 && roomy(k, c, room);
      labelled ||= label;
      out.push({ at: k, ...(label ? { label: String(seq) } : {}) });
    }
    if (labelled) continue;
    for (let t = first; t < out.length; t++) {
      if (!roomy(out[t].at, c, half)) continue;
      out[t].label = String(m.residues[out[t].at].seq);
      break;
    }
  }
  return out;
}

/** The scale's ticks: each 5 Å (each 10 Å past 40). */
export function scaleTicks(max: number): number[] {
  const step = max > 40 ? 10 : 5;
  return Array.from({ length: Math.floor(max / step) + 1 }, (_, k) => k * step);
}

const ordered = (a: PaeCell, b: PaeCell): PaeBox => ({
  i0: Math.min(a.i, b.i),
  i1: Math.max(a.i, b.i),
  j0: Math.min(a.j, b.j),
  j1: Math.max(a.j, b.j),
});

type Spot = readonly [h: 'l' | 'r', v: 't' | 'd', dx: number, dy: number];
/**
 * Where the box's ✕ (18 px) goes, by a corner and a pixel offset from it: just outside the top-right, bottom-right,
 * top-left, bottom-left corner, clear of the handles (a handle spans 4 px before its point to 5 after); where none fits
 * in the plot (a box over most of it), `CloseInside`, below and left of the top-right handle. Never over a handle.
 */
const CloseSpots: readonly Spot[] = [
  ['r', 't', 6, -24],
  ['r', 'd', 6, 6],
  ['l', 't', -24, -24],
  ['l', 'd', -24, 6],
];
const CloseInside: Spot = ['r', 't', -24, 7];

export function PaePlot(props: PaePlotProps) {
  const m = props.matrix;
  const n = m.size;
  const canvas = (
    <canvas
      width={n}
      height={n}
      style="position: absolute; inset: 0; width: 100%; height: 100%; image-rendering: pixelated"
    />
  ) as HTMLCanvasElement;
  const g = canvas.getContext?.('2d');
  if (g) {
    const image = g.createImageData(n, n);
    paeImage(m, image.data);
    g.putImageData(image, 0, 0);
  }

  // The overlay, in the matrix's coordinates; strokes keep their width however the plot is scaled.
  const overlay = svg('svg', {
    viewBox: `0 0 ${n} ${n}`,
    preserveAspectRatio: 'none',
    style: 'position: absolute; inset: 0; width: 100%; height: 100%; overflow: visible; pointer-events: none',
  });
  const line = (attrs: Record<string, string | number>) =>
    overlay.appendChild(svg('line', { 'vector-effect': 'non-scaling-stroke', ...attrs }));
  // the diagonal: a residue against itself
  line({ x1: 0, y1: 0, x2: n, y2: n, stroke: 'rgba(255, 255, 255, 0.45)', 'stroke-width': 1, 'data-pae-diagonal': '' });
  const chains = paeChains(m);
  for (const c of chains.slice(1)) {
    const edge = { stroke: 'rgba(255, 255, 255, 0.85)', 'stroke-width': 1 };
    line({ x1: c.from, y1: 0, x2: c.from, y2: n, ...edge });
    line({ x1: 0, y1: c.from, x2: n, y2: c.from, ...edge });
  }
  // the box's two ranges on the diagonal, each a segment in its tone ((i0, i0)–(i1, i1), (j0, j0)–(j1, j1)): the aligned
  // wide under the scored narrow, so both read where they overlap; over the heat map, under the crosshair, the
  // keyboard's cursor, the box and its handles
  // a segment is cased in two outlines, a dark one outside a light one, so it reads on a dark cell and on a light one
  const segCasings: Element[] = [];
  const stroked = (w: number, stroke: string | undefined, extra: Record<string, string | number> = {}) =>
    line({
      'stroke-width': w,
      'stroke-linecap': 'butt',
      visibility: 'hidden',
      ...(stroke ? { stroke } : {}),
      ...extra,
    });
  // every casing first, so no casing is over a tone: the aligned line, then the scored over it
  const casings = (range: string, width: number) =>
    segCasings.push(
      stroked(width + 3, 'rgba(0, 0, 0, 0.7)', { 'data-pae-diagonal-casing': range }),
      stroked(width + 1.5, 'rgba(255, 255, 255, 0.95)', { 'data-pae-diagonal-casing': range }),
    );
  casings('aligned', 6);
  casings('scored', 2.5);
  const alignedSeg = stroked(6, undefined, { 'data-pae-diagonal-range': 'aligned' });
  const scoredSeg = stroked(2.5, undefined, { 'data-pae-diagonal-range': 'scored' });
  const casingOf = (range: string) => segCasings.filter((c) => c.getAttribute('data-pae-diagonal-casing') === range);
  const hair = { stroke: 'rgba(255, 255, 255, 0.75)', 'stroke-width': 1, visibility: 'hidden' };
  const across = line({ ...hair });
  const down = line({ ...hair });
  const cursorRect = overlay.appendChild(
    svg('rect', {
      fill: 'none',
      stroke: '#fff',
      'stroke-width': 1.5,
      'vector-effect': 'non-scaling-stroke',
      style: Halo,
      visibility: 'hidden',
    }),
  );
  // the box: its outline in the aligned tone; its ranges on the axes (`ranges`)
  const boxRect = overlay.appendChild(
    svg('rect', {
      fill: 'rgba(255, 255, 255, 0.14)',
      'stroke-width': 1.5,
      'vector-effect': 'non-scaling-stroke',
      style: Halo,
      visibility: 'hidden',
      'data-pae-box': '',
    }),
  );
  // the aligned range on the left axis, the scored on the top axis, in their tones (the diagonal's segments beside)
  const range = (vertical: boolean) =>
    (
      <span
        data-pae-range={vertical ? 'aligned' : 'scored'}
        aria-hidden="true"
        style={`position: absolute; display: none; ${vertical ? 'left: 0; width: 3px' : 'top: 0; height: 3px'}; pointer-events: none`}
      />
    ) as HTMLElement;
  const ranges = [range(true), range(false)];

  // its handles (corners and edges' middles), HTML over the plot so they keep their size; each its resize cursor
  type Edges = { top: boolean; bottom: boolean; left: boolean; right: boolean };
  const HandleSpots: readonly [x: 0 | 0.5 | 1, y: 0 | 0.5 | 1, cursor: string][] = [
    [0, 0, 'nwse-resize'],
    [0.5, 0, 'ns-resize'],
    [1, 0, 'nesw-resize'],
    [1, 0.5, 'ew-resize'],
    [1, 1, 'nwse-resize'],
    [0.5, 1, 'ns-resize'],
    [0, 1, 'nesw-resize'],
    [0, 0.5, 'ew-resize'],
  ];
  const handles = HandleSpots.map(
    ([x, y, cursor]) =>
      (
        <span
          data-pae-handle={`${x},${y}`}
          aria-hidden="true"
          style={`position: absolute; display: none; width: 7px; height: 7px; margin: -4px 0 0 -4px; background: #fff; border: 1px solid; border-radius: 1px; cursor: ${cursor}; pointer-events: none`}
        />
      ) as HTMLElement,
  );

  // the tones, as the 3D view draws them (the pane's: the plugin's mark tones)
  bind(props.tones, (t) => {
    boxRect.setAttribute('stroke', t.aligned);
    alignedSeg.setAttribute('stroke', t.aligned);
    scoredSeg.setAttribute('stroke', t.scored);
    ranges[0].style.background = t.aligned;
    ranges[1].style.background = t.scored;
    for (const h of handles) h.style.borderColor = t.aligned;
  });

  const box = new State<PaeBox | undefined>(undefined);
  /** The cell the pointer is on, else the keyboard's cursor: the pair line and the crosshair. */
  const at = new State<PaeCell | undefined>(undefined);
  /** The keyboard's cell cursor, and where a Shift+arrow box grows from. */
  let cursor: PaeCell | undefined;
  let anchor: PaeCell | undefined;

  const pct = (k: number) => `${(100 * k) / n}%`;
  // the ✕ by `CloseSpots`, the first that fits in the plot (any before the plot is laid out)
  const placeClose = (b: PaeBox) => {
    const size = plot.getBoundingClientRect().width;
    const k = { l: b.j0, r: b.j1 + 1, t: b.i0, d: b.i1 + 1 };
    const fits = ([h, v, dx, dy]: Spot) => {
      const x = (k[h] * size) / n + dx;
      const y = (k[v] * size) / n + dy;
      return !size || (x >= 0 && y >= 0 && x + 18 <= size && y + 18 <= size);
    };
    const spot = CloseSpots.find(fits) ?? CloseInside;
    close.style.left = `calc(${pct(k[spot[0]])} + ${spot[2]}px)`;
    close.style.top = `calc(${pct(k[spot[1]])} + ${spot[3]}px)`;
  };
  const drawBox = (b: PaeBox | undefined) => {
    for (const el of [boxRect, alignedSeg, scoredSeg, ...segCasings]) shown(el, !!b);
    for (const h of [...handles, ...ranges]) h.style.display = b ? 'block' : 'none';
    close.style.display = b ? '' : 'none';
    if (!b) return;
    setAttrs(boxRect, { x: b.j0, y: b.i0, width: b.j1 - b.j0 + 1, height: b.i1 - b.i0 + 1 });
    const aligned = { x1: b.i0, y1: b.i0, x2: b.i1 + 1, y2: b.i1 + 1 };
    const scored = { x1: b.j0, y1: b.j0, x2: b.j1 + 1, y2: b.j1 + 1 };
    for (const el of [alignedSeg, ...casingOf('aligned')]) setAttrs(el, aligned);
    for (const el of [scoredSeg, ...casingOf('scored')]) setAttrs(el, scored);
    placeClose(b);
    Object.assign(ranges[0].style, { top: pct(b.i0), height: pct(b.i1 + 1 - b.i0) });
    Object.assign(ranges[1].style, { left: pct(b.j0), width: pct(b.j1 + 1 - b.j0) });
    HandleSpots.forEach(([x, y], k) => {
      handles[k].style.left = pct(b.j0 + x * (b.j1 + 1 - b.j0));
      handles[k].style.top = pct(b.i0 + y * (b.i1 + 1 - b.i0));
    });
  };
  const drawHair = (c: PaeCell | undefined, keyed: boolean) => {
    shown(across, !!c);
    shown(down, !!c);
    shown(cursorRect, !!c && keyed);
    if (!c) return;
    setAttrs(across, { x1: 0, y1: c.i + 0.5, x2: n, y2: c.i + 0.5 });
    setAttrs(down, { x1: c.j + 0.5, y1: 0, x2: c.j + 0.5, y2: n });
    setAttrs(cursorRect, { x: c.j, y: c.i, width: 1, height: 1 });
  };

  let lastKey = -1;
  /** The cell under the pointer or the cursor changed: drawn, and told once a change (the highlight's write). */
  const point = (c: PaeCell | undefined, keyed = false) => {
    drawHair(c, keyed);
    const key = c ? c.i * n + c.j : -1;
    if (key === lastKey) return;
    lastKey = key;
    at.set(c);
    props.onHover?.(c);
  };
  const setBox = (b: PaeBox | undefined) => {
    box.set(b);
    drawBox(b);
    props.onBox?.(b);
  };
  const clearBox = () => {
    anchor = undefined;
    setBox(undefined);
  };
  // the box's ✕ (the shared pattern for a control on a drawing): beside the plot, not in it (an image's content is
  // presentational), placed over it by `drawBox`; the focus goes back to the plot
  const close = (
    <OverlayButton
      label="Clear the box"
      style="display: none"
      onClick={() => {
        clearBox();
        plot.focus();
      }}
    />
  ) as HTMLElement;
  close.setAttribute('data-pae-close', '');

  const plot = (
    <div
      data-pae-plot=""
      role="img"
      tabIndex={0}
      aria-label={`${m.name}: ${n} by ${n} residues. Arrows move a cell cursor, Shift+arrows grow a box, Enter selects the pair.`}
      style="position: relative; aspect-ratio: 1; overflow: hidden; border-radius: var(--msui-radius-sm); background: var(--msui-inner); box-shadow: 0 0 0 1px var(--msui-line); cursor: crosshair; touch-action: none; outline-offset: 2px"
    >
      {canvas}
      {overlay}
      {handles}
      {ranges}
    </div>
  ) as HTMLElement;

  // --- the pointer: once a frame; a drag draws a box, on its edges resizes it, inside moves it; a press picks ---
  const Grab = 6;
  type Drag = {
    kind: 'new' | 'resize' | 'move';
    i: number;
    j: number;
    x: number;
    y: number;
    from?: PaeBox;
    edges?: Edges;
    moved: boolean;
  };
  let pressed: Drag | undefined;
  let px = 0;
  let py = 0;
  let inside = false;
  const rect = () => plot.getBoundingClientRect();
  const cellAt = (x: number, y: number) => {
    const r = rect();
    return r.width > 0 ? paeCellAt(m, (x - r.left) / r.width, (y - r.top) / r.height) : undefined;
  };
  const clampCell = (x: number, y: number): PaeCell => {
    const r = rect();
    const f = (v: number) => Math.min(0.999999, Math.max(0, v));
    return paeCellAt(m, f((x - r.left) / (r.width || 1)), f((y - r.top) / (r.height || 1)))!;
  };
  /**
   * Which of the box's edges a point grabs: `Grab` px outside an edge, and inside it at most a third of the box's side,
   * so a small box keeps a middle that moves it (its four edges at once collapsed it to the pressed cell); of two
   * opposite edges the nearer one.
   */
  const grab = (v: number, a: number, b: number): 'a' | 'b' | undefined => {
    const inner = Math.min(Grab, (b - a) / 3);
    const nearA = v > a - Grab && v < a + inner;
    const nearB = v > b - inner && v < b + Grab;
    if (nearA && nearB) return Math.abs(v - a) <= Math.abs(v - b) ? 'a' : 'b';
    return nearA ? 'a' : nearB ? 'b' : undefined;
  };
  const onBox = (x: number, y: number): { edges?: Edges; inside: boolean } | undefined => {
    const b = box.value;
    const r = rect();
    if (!b || !(r.width > 0)) return undefined;
    const cell = r.width / n;
    const [lx, ly] = [x - r.left, y - r.top];
    const [x0, x1, y0, y1] = [b.j0 * cell, (b.j1 + 1) * cell, b.i0 * cell, (b.i1 + 1) * cell];
    const alongX = lx > x0 - Grab && lx < x1 + Grab;
    const alongY = ly > y0 - Grab && ly < y1 + Grab;
    const gx = alongY ? grab(lx, x0, x1) : undefined;
    const gy = alongX ? grab(ly, y0, y1) : undefined;
    const edges = { top: gy === 'a', bottom: gy === 'b', left: gx === 'a', right: gx === 'b' };
    if (gx || gy) return { edges, inside: false };
    return lx > x0 && lx < x1 && ly > y0 && ly < y1 ? { inside: true } : undefined;
  };
  const cursorFor = (hit: ReturnType<typeof onBox>) => {
    if (!hit) return 'crosshair';
    if (!hit.edges) return 'move';
    const { top, bottom, left, right } = hit.edges;
    if ((top && left) || (bottom && right)) return 'nwse-resize';
    if ((top && right) || (bottom && left)) return 'nesw-resize';
    return top || bottom ? 'ns-resize' : 'ew-resize';
  };
  const dragged = (d: Drag, c: PaeCell): PaeBox => {
    if (d.kind === 'move' && d.from) {
      const b = d.from;
      const di = Math.min(n - 1 - b.i1, Math.max(-b.i0, c.i - d.i));
      const dj = Math.min(n - 1 - b.j1, Math.max(-b.j0, c.j - d.j));
      return { i0: b.i0 + di, i1: b.i1 + di, j0: b.j0 + dj, j1: b.j1 + dj };
    }
    if (d.kind === 'resize' && d.from && d.edges) {
      const b = d.from;
      const e = d.edges;
      // the grabbed edges follow the pointer; past the opposite edge the box turns over
      return ordered(
        { i: e.top ? c.i : b.i0, j: e.left ? c.j : b.j0 },
        { i: e.bottom ? c.i : b.i1, j: e.right ? c.j : b.j1 },
      );
    }
    return ordered(d, c);
  };
  const update = () => {
    if (pressed) {
      drawBox(dragged(pressed, clampCell(px, py)));
      drawHair(undefined, false);
      return;
    }
    plot.style.cursor = inside ? cursorFor(onBox(px, py)) : 'crosshair';
    // off the plot: the keyboard's cursor while the plot has the focus, else nothing (the crosshair stayed drawn)
    const keyed = !inside && !!cursor && focused();
    point(inside ? cellAt(px, py) : keyed ? cursor : undefined, keyed);
  };
  const focused = () => plot.ownerDocument.activeElement === plot;
  const updating = frames(update);
  const dragging = drag<Drag>(plot, {
    start: (e) => {
      if (e.button !== 0) return undefined;
      const c = cellAt(e.clientX, e.clientY);
      if (!c) return undefined;
      const hit = onBox(e.clientX, e.clientY);
      const kind = hit?.edges ? 'resize' : hit?.inside ? 'move' : 'new';
      pressed = { kind, ...c, x: e.clientX, y: e.clientY, from: box.value, edges: hit?.edges, moved: false };
      return pressed;
    },
    move: (e, d) => {
      px = e.clientX;
      py = e.clientY;
      if (!d.moved && Math.hypot(e.clientX - d.x, e.clientY - d.y) > 4) d.moved = true;
      if (d.moved) updating.request();
    },
    end: (d, how, e) => {
      pressed = undefined;
      if (how === 'cancel' || !e) {
        drawBox(box.value);
        return updating.request();
      }
      // a press without a drag: the pair, while no box is shown (a pair or a box, one at a time); with one, a press off
      // the box clears it (a box filling the plot leaves no room to draw another: its ✕, Escape)
      if (!d.moved) {
        if (!box.value) return props.onPick?.({ i: d.i, j: d.j });
        if (d.kind === 'new') clearBox();
        return updating.request();
      }
      anchor = undefined;
      setBox(dragged(d, clampCell(e.clientX, e.clientY)));
      updating.request();
    },
  });
  on<PointerEvent>(plot, 'pointermove', (e) => {
    px = e.clientX;
    py = e.clientY;
    inside = true;
    if (!pressed) updating.request();
  });
  on(plot, 'pointerleave', () => {
    inside = false;
    if (!pressed) updating.request();
  });

  // --- the keys: a cell cursor (arrows), a box grown from it (Shift+arrows), Enter selects the pair ---
  const Moves: Record<string, [number, number]> = {
    ArrowUp: [-1, 0],
    ArrowDown: [1, 0],
    ArrowLeft: [0, -1],
    ArrowRight: [0, 1],
  };
  const clamp = (v: number) => Math.min(n - 1, Math.max(0, v));
  on<KeyboardEvent>(plot, 'keydown', (e) => {
    // Escape during a drag ends it, the box as it was; again, it clears the box
    if (e.key === 'Escape' && dragging.active) {
      e.stopPropagation();
      dragging.cancel();
      return;
    }
    const move = Moves[e.key];
    if (move) {
      e.preventDefault();
      const from = cursor ?? { i: 0, j: 0 };
      const next = cursor ? { i: clamp(from.i + move[0]), j: clamp(from.j + move[1]) } : from;
      if (e.shiftKey) {
        anchor ??= from;
        setBox(ordered(anchor, next));
      } else anchor = undefined;
      cursor = next;
      point(next, true);
      return;
    }
    if (e.key === 'Enter' && cursor) {
      e.preventDefault();
      if (!box.value) props.onPick?.(cursor);
      return;
    }
    if (e.key === 'Escape' && box.value) {
      e.stopPropagation();
      clearBox();
    }
  });
  on(plot, 'blur', () => {
    if (!inside) point(undefined);
  });
  // the atom menu's residue: the cursor goes there
  if (props.cursor)
    bind(props.cursor, (c) => {
      if (!c) return;
      cursor = { i: clamp(c.i), j: clamp(c.j) };
      anchor = undefined;
      point(cursor, true);
    });
  // what the plot lit and marked goes with it (another structure picked, its PAE gone, the pane closed)
  onCleanup(() => {
    if (lastKey >= 0) props.onHover?.(undefined);
    if (box.value) props.onBox?.(undefined);
  });

  // --- the axes: chain bands for a complex, the ticks by chain letter and number ---
  const complex = chains.length > 1;
  const ticks = axisTicks(m);
  const band = (vertical: boolean) => (
    <div
      aria-hidden="true"
      style={`position: relative; ${vertical ? 'width: 14px; height: 100%' : 'height: 14px; width: 100%'}`}
    >
      {chains.map((c, k) => (
        <span
          data-pae-chain={c.label}
          style={`position: absolute; ${
            vertical
              ? `top: ${pct(c.from)}; height: ${pct(c.to - c.from)}; left: 0; right: 0`
              : `left: ${pct(c.from)}; width: ${pct(c.to - c.from)}; top: 0; bottom: 0`
          }; display: grid; place-items: center; overflow: hidden; font-size: 10px; font-weight: 600; color: var(--msui-text-muted); background: color-mix(in oklab, var(--msui-text), transparent ${k % 2 ? 90 : 84}%); border-radius: 2px`}
        >
          {c.to - c.from >= n / 24 ? c.label : ''}
        </span>
      ))}
    </div>
  );
  /** A tick's label: a chain's start says its letter, a number its residue. */
  const tickLabel = (t: (typeof ticks)[number]) => (t.start ? m.residues[t.at].chain : t.label);
  const yAxis = (
    <div aria-hidden="true" data-pae-axis="aligned" style="position: relative; width: 30px">
      {ticks.map((t) => (
        <>
          <span
            style={`position: absolute; right: 0; top: ${pct(t.at + 0.5)}; width: ${t.start ? 6 : 3}px; height: 1px; background: var(--msui-text-subtle)`}
          />
          {tickLabel(t) ? (
            <span
              style={`${Tick}; right: 8px; top: ${pct(t.at + 0.5)}; transform: translateY(-50%); ${t.start ? 'font-weight: 600' : ''}`}
            >
              {tickLabel(t)}
            </span>
          ) : null}
        </>
      ))}
    </div>
  );
  const xAxis = (
    <div aria-hidden="true" data-pae-axis="scored" style="position: relative; height: 18px">
      {ticks.map((t) => (
        <>
          <span
            style={`position: absolute; top: 0; left: ${pct(t.at + 0.5)}; height: ${t.start ? 6 : 3}px; width: 1px; background: var(--msui-text-subtle)`}
          />
          {tickLabel(t) ? (
            <span
              style={`${Tick}; top: 7px; left: ${pct(t.at + 0.5)}; transform: translateX(-50%); ${t.start ? 'font-weight: 600' : ''}`}
            >
              {tickLabel(t)}
            </span>
          ) : null}
        </>
      ))}
    </div>
  );

  // --- the pLDDT strips along both axes (the confidence bands), shown while `strips` holds ---
  const plddt = m.plddt;
  const stripCanvas = (vertical: boolean) => {
    const c = (
      <canvas
        width={vertical ? 1 : n}
        height={vertical ? n : 1}
        aria-hidden="true"
        style="position: absolute; inset: 0; width: 100%; height: 100%; image-rendering: pixelated; border-radius: 1px"
      />
    ) as HTMLCanvasElement;
    const g2 = plddt && c.getContext?.('2d');
    if (g2) {
      const img = g2.createImageData(c.width, c.height);
      for (let k = 0; k < n; k++) {
        const color = plddtColor(plddt[k]);
        img.data[k * 4] = (color >> 16) & 0xff;
        img.data[k * 4 + 1] = (color >> 8) & 0xff;
        img.data[k * 4 + 2] = color & 0xff;
        img.data[k * 4 + 3] = Number.isNaN(plddt[k]) ? 0 : 255;
      }
      g2.putImageData(img, 0, 0);
    }
    return c;
  };
  const on_ = derive(props.strips, (s) => s && !!plddt);
  const withStrip = (child?: Node) => (
    <div
      data-pae-strip=""
      style={derive(on_, (s) => (s ? 'display: block; position: relative; min-width: 0' : 'display: none'))}
    >
      {child ?? null}
    </div>
  );
  const legend = (
    <div
      aria-label="pLDDT bands"
      style={derive(on_, (s) => `display: ${s ? 'flex' : 'none'}; flex-wrap: wrap; gap: 2px 10px; ${Muted}`)}
    >
      {PlddtBands.map((b) => (
        <span>
          <span
            style={`display: inline-block; width: 10px; height: 10px; border-radius: 2px; margin-right: 4px; vertical-align: -1px; background: ${hex(b.color)}`}
          />
          {b.label} {b.range}
        </span>
      ))}
    </div>
  );

  // --- the scale: the ramp, a tick each 5 Å (10 past 40) ---
  const max = m.max || 1;
  const scale = (
    <div
      data-pae-scale=""
      style="display: grid; gap: 2px"
      aria-label={`Expected position error, 0 to ${m.max.toFixed(0)} Å`}
    >
      <div
        style={`height: 8px; border-radius: 4px; background: linear-gradient(to right, ${PaeColorStyles.low}, ${PaeColorStyles.high}); box-shadow: inset 0 0 0 1px var(--msui-line)`}
      />
      <div aria-hidden="true" style="position: relative; height: 16px">
        {scaleTicks(m.max).map((v) => {
          const x = (100 * v) / max;
          const shift = v === 0 ? '0' : v >= m.max ? '-100%' : '-50%';
          return (
            <>
              <span
                style={`position: absolute; top: 0; left: ${x}%; width: 1px; height: 3px; background: var(--msui-text-subtle)`}
              />
              <span style={`${Tick}; top: 5px; left: ${x}%; transform: translateX(${shift})`}>{String(v)}</span>
            </>
          );
        })}
      </div>
      <div style="display: flex; align-items: center; justify-content: space-between; gap: var(--msui-space-2)">
        <span style={Muted}>Expected position error (Å)</span>
        {plddt ? (
          <Button
            variant="ghost"
            size="xs"
            pressed={props.strips}
            title="Each residue's pLDDT along the axes"
            onClick={() => props.onStrips?.(!props.strips.value)}
          >
            pLDDT
          </Button>
        ) : null}
      </div>
      {plddt ? legend : null}
    </div>
  );

  const idle = 'Point at a cell; drag a box to compare two ranges.';
  const grid = derive(on_, (s) => {
    const strip = s ? '6px ' : '';
    const lead = complex ? '14px ' : '';
    return `display: grid; grid-template-columns: 30px ${lead}${strip}minmax(0, 1fr); grid-template-rows: ${lead}${strip}auto auto; gap: 2px`;
  });
  return (
    <div data-pae-plot-root="" style="display: grid; gap: var(--msui-space-2); min-width: 0">
      <div style={grid}>
        {complex ? (
          <>
            <span />
            <span />
            {plddt ? withStrip() : null}
            {band(false)}
          </>
        ) : null}
        {plddt ? (
          <>
            {withStrip()}
            {complex ? withStrip() : null}
            {withStrip()}
            {withStrip(stripCanvas(false))}
          </>
        ) : null}
        {yAxis}
        {complex ? band(true) : null}
        {plddt ? withStrip(stripCanvas(true)) : null}
        <div style="position: relative; min-width: 0">
          {plot}
          {close}
        </div>
        <span />
        {complex ? <span /> : null}
        {plddt ? withStrip() : null}
        {xAxis}
      </div>
      <div style={`display: flex; justify-content: space-between; ${Muted}`} aria-hidden="true">
        <span>↓ Aligned residue</span>
        <span>Scored residue →</span>
      </div>
      {scale}
      {/* under the scale, so nothing above the plot moves: the pair line, then the box's summary */}
      <p data-pae-pair-line="" style={`margin: 0; min-height: 1.5em; ${Muted}`} aria-live="polite">
        {derive(at, (c) => (c ? pairLine(m, c) : idle))}
      </p>
      <Show when={derive(box, (b) => !!b)}>
        {() => (
          <BoxSummary
            matrix={m}
            box={box}
            tones={props.tones}
            onClear={clearBox}
            onSelect={() => box.value && props.onSelectBox?.(box.value)}
          />
        )}
      </Show>
    </div>
  );
}

/** The box's ranges in their tones and its mean error; ✕ clears it (and its marks), Select selects both ranges. */
function BoxSummary(props: {
  matrix: PaeMatrix;
  box: ReadonlyState<PaeBox | undefined>;
  tones: ReadonlyState<PaeTones>;
  onClear(): void;
  onSelect(): void;
}) {
  const m = props.matrix;
  const swatch = (color: string) =>
    `display: inline-block; width: 10px; height: 10px; border-radius: 2px; margin-right: 6px; vertical-align: -1px; background: ${color}`;
  const text = (f: (b: PaeBox) => string) => derive(props.box, (b) => (b ? f(b) : ''));
  return (
    <div
      data-pae-summary=""
      aria-live="polite"
      style="display: grid; grid-template-columns: minmax(0, 1fr) auto auto; align-items: center; gap: var(--msui-space-1); padding: var(--msui-space-1) var(--msui-space-2); border-radius: var(--msui-radius-md); background: var(--msui-inner); font-size: var(--msui-text-xs)"
    >
      <div style="display: grid; gap: 2px; min-width: 0">
        <span data-pae-aligned="">
          <span style={derive(props.tones, (t) => swatch(t.aligned))} />
          {text((b) => `Aligned ${paeRangeLabel(m, b.i0, b.i1)}`)}
        </span>
        <span data-pae-scored="">
          <span style={derive(props.tones, (t) => swatch(t.scored))} />
          {text((b) => `Scored ${paeRangeLabel(m, b.j0, b.j1)}`)}
        </span>
        <span data-pae-mean="" style="color: var(--msui-text-muted)">
          {text((b) => {
            const mean = paeBoxMean(m, b.i0, b.i1, b.j0, b.j1);
            return `Mean error ${Number.isNaN(mean) ? '–' : `${mean.toFixed(1)} Å`}`;
          })}
        </span>
      </div>
      <Button variant="ghost" size="xs" title="Select both ranges" onClick={props.onSelect}>
        Select
      </Button>
      <Button
        variant="ghost"
        size="xs"
        icon={<Icon name="x" size={14} />}
        title="Clear the box"
        onClick={props.onClear}
      />
    </div>
  );
}
