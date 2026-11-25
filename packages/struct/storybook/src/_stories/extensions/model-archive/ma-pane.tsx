/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage pane "Predicted aligned error" (the extension's view in the place "Stage pane"): the structure picker when
// several, the heat map with its axes (residue numbers and chain letters), chain bands, confidence strips and main
// diagonal, the crosshair, a click selecting the pair, a dragged box marking both ranges in two tones (the rest dimmed),
// moved and resized by its edges and corners, with its mean error and its ×; the scale; the empty state with its Fetch.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Caption } from '@molstar/ui/components/caption/caption';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Legend } from '@molstar/ui/components/legend/legend';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import { type Child, drag, frames, observeResize, on, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import {
  ALIGNED,
  boxMean,
  chainColor,
  HOVER,
  type MaStructure,
  PaeStops,
  PlddtBands,
  paeRgba,
  plddtColor,
  rangeLabel,
  residueName,
  SCORED,
  targetOf,
} from './ma-data.js';
import type { MaMock, PaeBox, Range } from './ma-model.js';

const clamp = (v: number, lo: number, hi: number) => Math.max(lo, Math.min(hi, v));

/** The pane's body: the picker when several, then the shown structure's plot, its empty state or its fetch. */
export function PaePane(props: { mock: MaMock }) {
  const { mock } = props;
  const { plugin } = mock;
  const box = new State({ w: 0, h: 0 });
  let el!: HTMLElement;
  const several = mock.structures.length > 1;
  const picker = several
    ? new ParamsFormModel(
        {
          structure: PD.Select(
            mock.shown.value,
            mock.structures.map((s) => [s.id, s.label] as [string, string]),
          ),
        },
        { structure: mock.shown.value },
        { onChange: (v) => plugin.commands.run('pae.show', { structure: v.structure }) },
      )
    : undefined;
  if (picker) watch([mock.shown], () => picker.load({ structure: mock.shown.value }));
  const body = (
    <div
      ref={(e: HTMLElement) => {
        el = e;
      }}
      style="min-width: 0;"
    >
      <ViewStack>
        {picker ? <ParamsForm form={picker} /> : null}
        <Show when={mock.shown}>
          {(id) => {
            const s = mock.structure(id)!;
            return (
              <Show when={mock.pae(id)}>
                {(st) =>
                  st === 'loaded' ? (
                    <PaePlot mock={mock} s={s} box={box} />
                  ) : st === 'fetchable' ? (
                    <ViewEmpty
                      action={
                        <Button
                          variant="primary"
                          icon={<Icon name="download" />}
                          onClick={() => plugin.commands.run('pae.fetch', { structure: s.id })}
                        >
                          Fetch PAE (AlphaFold DB)
                        </Button>
                      }
                    >
                      {`${s.label} has no PAE loaded. AlphaFold DB has one for it.`}
                    </ViewEmpty>
                  ) : (
                    <div class="msui-list">
                      <ViewRow icon="loader-circle" label="Fetching the PAE from AlphaFold DB…" />
                    </div>
                  )
                }
              </Show>
            );
          }}
        </Show>
      </ViewStack>
    </div>
  );
  // The column's width and the body's height: the plot is square, the width capped by the height.
  const bodyOf = () => el.closest('[data-view-body]') ?? el;
  const measure = () => box.set({ w: Math.round(el.clientWidth), h: Math.round(bodyOf().clientHeight) });
  observeResize(el, measure);
  const bodyObserver = observeResize(undefined, measure);
  queueMicrotask(() => {
    measure();
    bodyObserver?.observe(bodyOf());
  });
  return body;
}

/** A strip of data colors along an axis, one cell per residue. */
function Strip(props: { colors: readonly string[]; vertical?: ReadonlyState<number>; shown?: ReadonlyState<boolean> }) {
  const n = props.colors.length;
  const v = props.vertical;
  const shown = props.shown ?? new State(true);
  return (
    <svg
      viewBox={v ? `0 0 1 ${n}` : `0 0 ${n} 1`}
      preserveAspectRatio="none"
      // A vertical strip is the plot's height (its viewBox would make it as tall as it is wide otherwise).
      // Hidden, a strip keeps its place: toggling the strips moves nothing.
      style={derive([v ?? new State(0), shown], (px, on) =>
        v
          ? `width: 4px; height: ${px}px; display: block; visibility: ${on ? 'visible' : 'hidden'};`
          : `width: 100%; height: 4px; display: block; visibility: ${on ? 'visible' : 'hidden'};`,
      )}
      aria-hidden="true"
    >
      {props.colors.map((c, k) => (
        <rect x={v ? 0 : k} y={v ? k : 0} width={1} height={1} fill={c} />
      ))}
    </svg>
  );
}

// The axes' gutters (px): the left one holds the chain letters and the residue numbers, the top one both on two lines.
const AxisLeft = 36;
const AxisTop = 30;
/** The strips and their gaps between a gutter and the plot: gap, 4, gap, 4, gap. */
const Strips = 14;
// ui: a plot's axes (residue ticks, chain letters) and a scale's ticks have no @molstar/ui component; drawn in SVG with
// the xs type and the muted text tokens.
const axisText = 'font-size: var(--msui-text-xs); font-family: var(--msui-font-sans); fill: var(--msui-text-muted);';
const chainText = 'font-size: var(--msui-text-xs); font-family: var(--msui-font-sans); fill: var(--msui-text);';

/** The tick step: the smallest of these whose ticks stand 28 px apart at the plot's scale. */
const tickStep = (px: number, n: number) => [10, 20, 50, 100, 200, 500].find((k) => (k * px) / n >= 28) ?? 1000;

/**
 * One axis' gutter: per chain its letter (centred on its run) and residue numbers every step (chain-local), a tick under
 * each; a longer tick where a chain starts; the box's range in its tone along the plot's edge.
 */
function Axis(props: {
  s: MaStructure;
  side: ReadonlyState<number>;
  vertical: boolean;
  range: ReadonlyState<Range | undefined>;
  tone: string;
}) {
  const { s, vertical } = props;
  const N = s.n;
  const depth = vertical ? AxisLeft : AxisTop;
  return (
    <Show when={props.side}>
      {(px) => {
        const at = (i: number) => (i * px) / N;
        const step = tickStep(px, N);
        const marks: Child[] = [];
        for (const c of s.chains) {
          const a = at(c.from);
          const b = at(c.from + c.length);
          const mid = (a + b) / 2;
          marks.push(
            vertical ? (
              <text x={0} y={mid} dominant-baseline="middle" style={chainText}>
                {c.id}
              </text>
            ) : (
              <text x={mid} y={7} text-anchor="middle" dominant-baseline="middle" style={chainText}>
                {c.id}
              </text>
            ),
          );
          if (c.from > 0) {
            marks.push(
              vertical ? (
                <line x1={depth - 8} x2={depth} y1={a} y2={a} stroke="currentColor" stroke-opacity="0.5" />
              ) : (
                <line x1={a} x2={a} y1={depth - 8} y2={depth} stroke="currentColor" stroke-opacity="0.5" />
              ),
            );
          }
          for (let k = step; k <= c.length; k += step) {
            const p = at(c.from + k - 0.5);
            if (b - p < 8) continue;
            marks.push(
              vertical ? (
                <>
                  <line x1={depth - 3} x2={depth} y1={p} y2={p} stroke="currentColor" stroke-opacity="0.5" />
                  <text x={depth - 5} y={p} text-anchor="end" dominant-baseline="middle" style={axisText}>
                    {String(k)}
                  </text>
                </>
              ) : (
                <>
                  <line x1={p} x2={p} y1={depth - 3} y2={depth} stroke="currentColor" stroke-opacity="0.5" />
                  <text x={p} y={depth - 10} text-anchor="middle" dominant-baseline="middle" style={axisText}>
                    {String(k)}
                  </text>
                </>
              ),
            );
          }
        }
        const bar = derive(props.range, (r) => (r ? { from: at(r[0]), len: at(r[1] + 1) - at(r[0]) } : undefined));
        return (
          <svg
            width={vertical ? depth : px}
            height={vertical ? px : depth}
            viewBox={vertical ? `0 0 ${depth} ${px}` : `0 0 ${px} ${depth}`}
            style="display: block; overflow: visible; color: var(--msui-text-muted);"
            aria-hidden="true"
            data-mock={vertical ? 'axis-aligned' : 'axis-scored'}
          >
            <rect
              x={vertical ? depth - 3 : derive(bar, (r) => r?.from ?? 0)}
              y={vertical ? derive(bar, (r) => r?.from ?? 0) : depth - 3}
              width={vertical ? 3 : derive(bar, (r) => r?.len ?? 0)}
              height={vertical ? derive(bar, (r) => r?.len ?? 0) : 3}
              fill={props.tone}
              visibility={derive(bar, (r) => (r ? 'visible' : 'hidden'))}
            />
            {marks}
          </svg>
        );
      }}
    </Show>
  );
}

/** The scale under the plot: its caption, the greens across the block, ticks every 5 Å. */
function Scale(props: { width: ReadonlyState<number>; max: number }) {
  const id = `ma-pae-scale-${Math.random().toString(36).slice(2, 8)}`;
  const ticks = Array.from({ length: Math.floor(props.max / 5) + 1 }, (_, k) => k * 5);
  return (
    <Show when={props.width}>
      {(w) => (
        <svg
          width={w}
          height={40}
          viewBox={`0 0 ${w} 40`}
          style="display: block; overflow: visible; color: var(--msui-text-muted);"
          role="img"
          aria-label={`Expected position error, 0 to ${props.max} Å`}
          data-mock="scale"
        >
          <defs>
            <linearGradient id={id}>
              {PaeStops.map((p) => (
                <stop offset={p.t} stop-color={p.color} />
              ))}
            </linearGradient>
          </defs>
          <text x={0} y={6} dominant-baseline="middle" style={axisText}>
            Expected position error (Å)
          </text>
          <rect x={0} y={14} width={w} height={8} fill={`url(#${id})`} />
          {ticks.map((v, k) => {
            const x = (v / props.max) * w;
            return (
              <>
                <line x1={x} x2={x} y1={22} y2={25} stroke="currentColor" stroke-opacity="0.5" />
                <text
                  x={x}
                  y={33}
                  text-anchor={k === 0 ? 'start' : k === ticks.length - 1 ? 'end' : 'middle'}
                  dominant-baseline="middle"
                  style={axisText}
                >
                  {String(v)}
                </text>
              </>
            );
          })}
        </svg>
      )}
    </Show>
  );
}

/** Which of the box's edges the pointer is on (within `HitPx`), or inside it. */
interface Edges {
  readonly t: boolean;
  readonly b: boolean;
  readonly l: boolean;
  readonly r: boolean;
}
const HitPx = 5;
const cursorOf = (e: Edges | 'inside' | undefined) => {
  if (!e) return 'crosshair';
  if (e === 'inside') return 'move';
  if ((e.t && e.l) || (e.b && e.r)) return 'nwse-resize';
  if ((e.t && e.r) || (e.b && e.l)) return 'nesw-resize';
  return e.l || e.r ? 'ew-resize' : 'ns-resize';
};

type DragState = {
  kind: 'draw' | 'move' | 'resize';
  i: number;
  j: number;
  x: number;
  y: number;
  orig?: PaeBox;
  edges?: Edges;
};

function PaePlot(props: { mock: MaMock; s: MaStructure; box: ReadonlyState<{ w: number; h: number }> }) {
  const { mock, s } = props;
  const { plugin } = mock;
  const N = s.n;

  // The map as an image (EC-225): one canvas, one pixel a cell, scaled by CSS.
  const image = document.createElement('canvas');
  image.width = N;
  image.height = N;
  image.style.cssText = 'position: absolute; inset: 0; width: 100%; height: 100%; image-rendering: pixelated;';
  const g = image.getContext('2d');
  if (g) {
    const data = g.createImageData(N, N);
    for (let k = 0; k < N * N; k++) data.data.set([...paeRgba(s.pae[k], s.paeMax), 255], k * 4);
    g.putImageData(data, 0, 0);
  }
  const chains = Array.from({ length: N }, (_, i) => chainColor(s, i));
  const confidence = Array.from(s.plddt, (v) => plddtColor(v));

  // The width less the left gutter, the two strips and their gaps, and the block's inset each side (`.msui-block`, 2 × 8);
  // the height less what is above and under the plot.
  const side = derive(props.box, (b) => clamp(Math.min(b.w - AxisLeft - Strips - 16, b.h - 300), 140, 640));
  const figureWidth = derive(side, (px) => AxisLeft + Strips + px);
  const grid = derive(
    side,
    (px) =>
      `display: grid; grid-template-columns: ${AxisLeft}px 4px 4px ${px}px; grid-template-rows: ${AxisTop}px 4px 4px ${px}px; gap: 2px; width: max-content;`,
  );
  const cursor = new State('crosshair');
  const plotStyle = derive(
    [side, cursor],
    (px, c) => `position: relative; width: ${px}px; height: ${px}px; touch-action: none; cursor: ${c};`,
  );

  // The crosshair: the plot's own pointer, else a residue another surface hovers (one hover target), else a residue the
  // pane was asked to show (the atom menu's "Show in PAE").
  const cross = derive([mock.hoverCell, mock.hovered, mock.pinned], (cell, hovered, pinned) => {
    if (cell) return cell;
    for (const k of hovered) {
      if (!k.startsWith(`${s.id}:`)) continue;
      const i = Number(k.slice(s.id.length + 1));
      return { i, j: i };
    }
    return pinned === undefined ? undefined : { i: pinned, j: pinned };
  });
  const shown = (on: boolean) => (on ? 'visible' : 'hidden');
  /** The box on this plot: the one being drawn, moved or resized, else the one drawn. */
  const shownBox = derive([mock.drawing, mock.box], (d, b) => {
    const x = d ?? b;
    return x && x.structure === s.id ? x : undefined;
  });
  const hasBox = derive(shownBox, (b) => !!b);
  const dim = derive(shownBox, (b) =>
    b
      ? `M0 0H${N}V${N}H0Z M${b.cols[0]} ${b.rows[0]}h${b.cols[1] - b.cols[0] + 1}v${b.rows[1] - b.rows[0] + 1}h${-(b.cols[1] - b.cols[0] + 1)}Z`
      : '',
  );
  const readout = derive(cross, (c) =>
    c
      ? `${residueName(s, c.i)} · ${residueName(s, c.j)} · ${s.pae[c.i * N + c.j].toFixed(1)} Å`
      : 'Point at a cell; drag a box to compare two ranges.',
  );
  /** The box in the plot's pixels: its edges, for the handles and its ×. */
  const boxPx = derive([shownBox, side], (b, px) =>
    b
      ? {
          x0: (b.cols[0] * px) / N,
          x1: ((b.cols[1] + 1) * px) / N,
          y0: (b.rows[0] * px) / N,
          y1: ((b.rows[1] + 1) * px) / N,
        }
      : undefined,
  );
  const handles = derive([boxPx, side], (r, px) => {
    if (!r) return '';
    const xm = (r.x0 + r.x1) / 2;
    const ym = (r.y0 + r.y1) / 2;
    const pts = [
      [r.x0, r.y0],
      [xm, r.y0],
      [r.x1, r.y0],
      [r.x1, ym],
      [r.x1, r.y1],
      [xm, r.y1],
      [r.x0, r.y1],
      [r.x0, ym],
    ];
    const h = 3;
    return pts
      .map(([x, y]) => [clamp(x, h, px - h), clamp(y, h, px - h)])
      .map(([x, y]) => `M${x - h} ${y - h}h${2 * h}v${2 * h}h${-2 * h}Z`)
      .join(' ');
  });
  // The box's ×: inside its top-right corner; a box too small to hold it has it just outside, kept in the plot.
  const clearAt = derive([boxPx, side], (r, px) => {
    if (!r) return 'position: absolute; visibility: hidden;';
    const inside = r.x1 - r.x0 >= 28 && r.y1 - r.y0 >= 28;
    const left = inside ? r.x1 - 22 : clamp(r.x1 + 2, 0, px - 20);
    const top = inside ? r.y0 + 2 : clamp(r.y0 - 22, 0, px - 20);
    return `position: absolute; left: ${left}px; top: ${top}px; display: flex;`;
  });

  let plot!: HTMLElement;
  const cellAt = (x: number, y: number) => {
    const r = plot.getBoundingClientRect();
    const cl = (v: number) => clamp(Math.floor(v * N), 0, N - 1);
    return { i: cl((y - r.top) / r.height), j: cl((x - r.left) / r.width) };
  };
  const boxOf = (rows: Range, cols: Range): PaeBox => {
    const r: Range = [Math.min(rows[0], rows[1]), Math.max(rows[0], rows[1])];
    const c: Range = [Math.min(cols[0], cols[1]), Math.max(cols[0], cols[1])];
    return { structure: s.id, rows: r, cols: c, mean: boxMean(s, r, c) };
  };
  /** Where a point is on the drawn box: an edge or corner (resize), inside (move), or neither (a new box). */
  const hitAt = (x: number, y: number): Edges | 'inside' | undefined => {
    const b = mock.box.value;
    if (!b || b.structure !== s.id) return undefined;
    const r = plot.getBoundingClientRect();
    const px = r.width / N;
    const [x0, x1] = [r.left + b.cols[0] * px, r.left + (b.cols[1] + 1) * px];
    const [y0, y1] = [r.top + b.rows[0] * px, r.top + (b.rows[1] + 1) * px];
    const inX = x >= x0 - HitPx && x <= x1 + HitPx;
    const inY = y >= y0 - HitPx && y <= y1 + HitPx;
    if (!inX || !inY) return undefined;
    const e = {
      t: Math.abs(y - y0) <= HitPx,
      b: Math.abs(y - y1) <= HitPx,
      l: Math.abs(x - x0) <= HitPx,
      r: Math.abs(x - x1) <= HitPx,
    };
    if (e.t || e.b || e.l || e.r) return e;
    return x > x0 && x < x1 && y > y0 && y < y1 ? 'inside' : undefined;
  };

  // Pointer events once a frame (EC-225); the channel written only when its cell changes.
  let pointer: { x: number; y: number } | undefined;
  let dragging: DragState | undefined;
  let previewing = false;
  const hoverFrame = frames(() => {
    if (dragging) return;
    if (!pointer) {
      cursor.set('crosshair');
      mock.hoverCell.set(undefined);
      if (previewing) {
        previewing = false;
        plugin.commands.run('highlight.clear', { channel: 'preview' });
      }
      return;
    }
    cursor.set(cursorOf(hitAt(pointer.x, pointer.y)));
    const c = cellAt(pointer.x, pointer.y);
    const cur = mock.hoverCell.value;
    if (cur && cur.i === c.i && cur.j === c.j) return;
    mock.hoverCell.set(c);
    mock.pinned.set(undefined);
    previewing = true;
    plugin.commands.run('highlight.set', {
      channel: 'preview',
      target: targetOf(s, [
        [c.i, c.i],
        [c.j, c.j],
      ]),
    });
  });
  /** The box the drag makes, from where it started to where the pointer is. */
  const draggedBox = (d: DragState, c: { i: number; j: number }): PaeBox => {
    const o = d.orig;
    if (d.kind === 'draw' || !o) return boxOf([d.i, c.i], [d.j, c.j]);
    if (d.kind === 'move') {
      const di = clamp(c.i - d.i, -o.rows[0], N - 1 - o.rows[1]);
      const dj = clamp(c.j - d.j, -o.cols[0], N - 1 - o.cols[1]);
      return boxOf([o.rows[0] + di, o.rows[1] + di], [o.cols[0] + dj, o.cols[1] + dj]);
    }
    const e = d.edges!;
    const rows: Range = e.t ? [c.i, o.rows[1]] : e.b ? [o.rows[0], c.i] : o.rows;
    const cols: Range = e.l ? [c.j, o.cols[1]] : e.r ? [o.cols[0], c.j] : o.cols;
    return boxOf(rows, cols);
  };
  const dragFrame = frames(() => {
    if (!dragging || !pointer) return;
    mock.drawing.set(draggedBox(dragging, cellAt(pointer.x, pointer.y)));
  });

  const clearBox = () => plugin.commands.run('highlight.clear', { owner: 'pae' });
  const slop = 4; // the click slop (interaction.md: viewerSpec.interaction.clickSlopPx)
  const view = (
    <>
      <div class="msui-block">
        <Caption label="Pair" value={readout} />
      </div>
      <div class="msui-block">
        <div style={grid} data-mock="figure">
          <span />
          <span />
          <span />
          <Axis s={s} side={side} vertical={false} range={derive(shownBox, (b) => b?.cols)} tone={SCORED} />
          <span />
          <span />
          <span />
          <Strip colors={chains} />
          <span />
          <span />
          <span />
          <Strip colors={confidence} shown={mock.strips} />
          <Axis s={s} side={side} vertical range={derive(shownBox, (b) => b?.rows)} tone={ALIGNED} />
          <Strip colors={chains} vertical={side} />
          <Strip colors={confidence} vertical={side} shown={mock.strips} />
          <div
            style={plotStyle}
            tabIndex={0}
            aria-label={`Predicted aligned error of ${s.label}`}
            data-mock="plot"
            ref={(e: HTMLElement) => {
              plot = e;
            }}
            on:pointermove={(ev: Event) => {
              const e = ev as PointerEvent;
              pointer = { x: e.clientX, y: e.clientY };
              if (dragging) dragFrame.request();
              else hoverFrame.request();
            }}
            on:pointerleave={() => {
              if (dragging) return;
              pointer = undefined;
              hoverFrame.request();
            }}
          >
            {image}
            <svg
              viewBox={`0 0 ${N} ${N}`}
              preserveAspectRatio="none"
              style="position: absolute; inset: 0; width: 100%; height: 100%; pointer-events: none;"
            >
              {/* The main diagonal (i = j: a residue aligned on itself), a reference line. */}
              <line
                x1={0}
                y1={0}
                x2={N}
                y2={N}
                stroke="#000000"
                stroke-opacity="0.35"
                stroke-width="1"
                vector-effect="non-scaling-stroke"
                data-mock="diagonal"
              />
              <rect
                x={0}
                width={N}
                height={1}
                y={derive(cross, (c) => c?.i ?? 0)}
                visibility={derive(cross, (c) => shown(!!c))}
                fill={HOVER}
                fill-opacity="0.45"
              />
              <rect
                y={0}
                height={N}
                width={1}
                x={derive(cross, (c) => c?.j ?? 0)}
                visibility={derive(cross, (c) => shown(!!c))}
                fill={HOVER}
                fill-opacity="0.45"
              />
              <path d={dim} fill-rule="evenodd" fill="#000000" fill-opacity="0.45" />
              {/* The diagonal across the box's span, corner to corner, in the scored tone. */}
              <line
                x1={derive(shownBox, (b) => b?.cols[0] ?? 0)}
                y1={derive(shownBox, (b) => b?.rows[0] ?? 0)}
                x2={derive(shownBox, (b) => (b ? b.cols[1] + 1 : 0))}
                y2={derive(shownBox, (b) => (b ? b.rows[1] + 1 : 0))}
                visibility={derive(hasBox, shown)}
                stroke={SCORED}
                stroke-width="2"
                vector-effect="non-scaling-stroke"
                data-mock="box-diagonal"
              />
              <rect
                x={derive(shownBox, (b) => b?.cols[0] ?? 0)}
                y={derive(shownBox, (b) => b?.rows[0] ?? 0)}
                width={derive(shownBox, (b) => (b ? b.cols[1] - b.cols[0] + 1 : 0))}
                height={derive(shownBox, (b) => (b ? b.rows[1] - b.rows[0] + 1 : 0))}
                visibility={derive(hasBox, shown)}
                fill="none"
                stroke={ALIGNED}
                stroke-width="1.5"
                vector-effect="non-scaling-stroke"
                data-mock="box-rect"
              />
            </svg>
            {/* The handles, in the plot's pixels: the corners and the edges' middles. */}
            <svg
              viewBox={derive(side, (px) => `0 0 ${px} ${px}`)}
              style="position: absolute; inset: 0; width: 100%; height: 100%; pointer-events: none;"
              aria-hidden="true"
            >
              <path
                d={handles}
                fill={ALIGNED}
                stroke="#000000"
                stroke-opacity="0.5"
                visibility={derive(hasBox, shown)}
                data-mock="handles"
              />
            </svg>
            <div style={clearAt} data-mock="box-clear">
              <Show when={hasBox}>
                {() => (
                  // Not ghost: a ghost icon on the heat map's greens is lost (dark on dark green); the default button
                  // carries its own surface over any data.
                  <Button size="xs" icon={<Icon name="x" />} title="Clear the box" onClick={clearBox} />
                )}
              </Show>
            </div>
          </div>
        </div>
      </div>
      <div class="msui-list">
        <ViewRow plain label="↓ Aligned residue" trailing={<span>Scored residue →</span>} data-mock="axis-words" />
      </div>
      <div class="msui-block">
        <Scale width={figureWidth} max={s.paeMax} />
      </div>
      <div class="msui-block">
        <Button
          size="sm"
          icon={<Icon name="layers" />}
          pressed={mock.strips}
          title="Show each residue's pLDDT along the axes"
          onClick={() => plugin.commands.run('pae.set-strips', { on: !mock.strips.value })}
        >
          Confidence strips
        </Button>
      </div>
      <Show when={mock.strips}>
        {() => (
          <div class="msui-block">
            <Legend items={PlddtBands.map((b) => ({ label: `${b.label} ${b.range}`, color: b.color }))} />
          </div>
        )}
      </Show>
      {/* The box's summary (live while it is dragged): each range with its tone, the mean error; × clears it. */}
      <Show when={hasBox}>
        {() => (
          <div class="msui-list" data-mock="box">
            <ViewRow
              icon={<ColorTile colors={[ALIGNED]} label="The aligned range's tone" />}
              label="Aligned"
              description={derive(shownBox, (b) => (b ? rangeLabel(s, b.rows[0], b.rows[1]) : ''))}
              trailing={
                <Button variant="ghost" size="xs" icon={<Icon name="x" />} title="Clear the box" onClick={clearBox} />
              }
            />
            <ViewRow
              icon={<ColorTile colors={[SCORED]} label="The scored range's tone" />}
              label="Scored"
              description={derive(shownBox, (b) => (b ? rangeLabel(s, b.cols[0], b.cols[1]) : ''))}
            />
            <ViewRow label="Mean error" description={derive(shownBox, (b) => (b ? `${b.mean.toFixed(1)} Å` : ''))} />
          </div>
        )}
      </Show>
    </>
  );

  const gesture = drag(plot, {
    start: (e) => {
      if (e.button !== 0 || (e.target as Element).closest('button')) return undefined;
      plot.focus();
      const c = cellAt(e.clientX, e.clientY);
      const hit = hitAt(e.clientX, e.clientY);
      const orig = mock.box.value?.structure === s.id ? mock.box.value : undefined;
      dragging = {
        kind: hit === undefined ? 'draw' : hit === 'inside' ? 'move' : 'resize',
        i: c.i,
        j: c.j,
        x: e.clientX,
        y: e.clientY,
        orig,
        edges: hit && hit !== 'inside' ? hit : undefined,
      };
      pointer = { x: e.clientX, y: e.clientY };
      return dragging;
    },
    move: (e) => {
      pointer = { x: e.clientX, y: e.clientY };
      dragFrame.request();
    },
    end: (st, how, e) => {
      dragging = undefined;
      const end = e ? { x: e.clientX, y: e.clientY } : { x: st.x, y: st.y };
      const c = cellAt(end.x, end.y);
      const moved = Math.hypot(end.x - st.x, end.y - st.y) >= slop;
      const b = how === 'up' && moved ? draggedBox(st, c) : undefined;
      // A cancel (Escape, a lost pointer) leaves the box as it was.
      mock.drawing.set(undefined);
      if (how !== 'up') return;
      if (!b) {
        // A click selects the pair: an action, so it replaces the selection (selection.previous brings it back).
        plugin.commands.run('selection.set', {
          summary: mock.summaryOf(s, [
            [c.i, c.i],
            [c.j, c.j],
          ]),
        });
        return;
      }
      mock.markBox(b);
    },
  });
  // Escape in the plot cancels a drag in progress, else clears its box; with neither it is the pane's (it closes). Taken
  // on the window's capture, before the card's own Escape (dismissable, the document's capture), which yields to a
  // default prevented.
  const win = plot.ownerDocument.defaultView;
  if (win) {
    on(
      win,
      'keydown',
      (e: KeyboardEvent) => {
        if (e.key !== 'Escape' || !plot.contains(e.target as Node)) return;
        if (gesture.active) gesture.cancel();
        else if (mock.box.value?.structure === s.id) clearBox();
        else return;
        e.preventDefault();
        e.stopPropagation();
      },
      { capture: true },
    );
  }
  onCleanup(() => {
    if (previewing) plugin.commands.run('highlight.clear', { channel: 'preview' });
    mock.hoverCell.set(undefined);
  });
  return view;
}
