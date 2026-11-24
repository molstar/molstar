/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The extension theme's own views (a PAE theme: its quick view and its editor): a fake matrix and a fake histogram,
// drawn on canvases. Crude on purpose.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { on, watch } from '@molstar/ui/dom';

const cells = 36;
/** A fake PAE: low near the diagonal and inside two domains, high between them. */
const pae = (i: number, j: number) => {
  const d = Math.abs(i - j);
  const domain = i < 18 === j < 18 ? 0 : 14;
  return Math.min(30, 1 + d * 0.35 + domain + ((i * 7 + j * 13) % 5) * 0.4);
};

function color(v: number, cutoff: number) {
  // AlphaFold-like: blue (low) to orange (high); above the cut-off the cell is drawn muted.
  const t = Math.min(1, v / 30);
  const h = 215 - 190 * t;
  return v <= cutoff ? `hsl(${h} 80% 52%)` : `hsl(${h} 12% 62%)`;
}

/** The small plot of a quick view: the matrix, cells over the cut-off muted. */
export function PaeThumb(props: { cutoff: ReadonlyState<number>; size?: number }) {
  const size = props.size ?? 44;
  const canvas = (
    <canvas
      width={cells}
      height={cells}
      style={`width: ${size}px; height: ${size}px; border-radius: var(--msui-radius-sm); image-rendering: pixelated;`}
    />
  ) as HTMLCanvasElement;
  watch([props.cutoff], () => {
    const g = canvas.getContext('2d');
    if (!g) return;
    for (let i = 0; i < cells; i++) {
      for (let j = 0; j < cells; j++) {
        g.fillStyle = color(pae(i, j), props.cutoff.value);
        g.fillRect(j, i, 1, 1);
      }
    }
  });
  return canvas;
}

/**
 * The theme's editor: a histogram of the matrix's values with the cut-off as a line to drag. The drag moves the line
 * here; the value is committed (one command, one undo step) when it is released.
 */
export function PaeEditor(props: { cutoff: ReadonlyState<number>; onCommit(value: number): void; width?: number }) {
  const w = props.width ?? 220;
  const h = 72;
  const live = new State(props.cutoff.value);
  watch([props.cutoff], () => live.set(props.cutoff.value));
  const bins = Array.from({ length: 30 }, (_, k) => {
    let c = 0;
    for (let i = 0; i < cells; i++) for (let j = 0; j < cells; j++) if (Math.floor(pae(i, j)) === k) c++;
    return c;
  });
  const max = Math.max(...bins);
  const canvas = (
    <canvas
      width={w}
      height={h}
      style={`width: 100%; max-width: ${w}px; height: ${h}px; touch-action: none; cursor: ew-resize; border-radius: var(--msui-radius-sm); background: var(--msui-surface-sunken);`}
    />
  ) as HTMLCanvasElement;
  watch([live], () => {
    const g = canvas.getContext('2d');
    if (!g) return;
    g.clearRect(0, 0, w, h);
    const bw = w / 30;
    bins.forEach((c, k) => {
      g.fillStyle = color(k + 0.5, live.value);
      g.fillRect(k * bw + 1, h - (c / max) * (h - 8), bw - 2, (c / max) * (h - 8));
    });
    const x = (live.value / 30) * w;
    g.fillStyle = getComputedStyle(canvas).getPropertyValue('--msui-accent') || '#06c';
    g.fillRect(x - 1, 0, 2, h);
  });
  const at = (e: PointerEvent) => {
    const r = canvas.getBoundingClientRect();
    live.set(Math.round(Math.max(1, Math.min(30, ((e.clientX - r.left) / r.width) * 30)) * 2) / 2);
  };
  let dragging = false;
  on<PointerEvent>(canvas, 'pointerdown', (e) => {
    dragging = true;
    canvas.setPointerCapture(e.pointerId);
    at(e);
  });
  on<PointerEvent>(canvas, 'pointermove', (e) => dragging && at(e));
  on(canvas, 'pointerup', () => {
    if (!dragging) return;
    dragging = false;
    props.onCommit(live.value);
  });
  return (
    <div style="display: grid; gap: var(--msui-space-1); padding-inline: var(--msui-inner);">
      {canvas}
      <span style="color: var(--msui-text-muted); font-size: var(--msui-text-xs);">
        PAE values of this model; drag the line for the cut-off ({live} Å)
      </span>
    </div>
  );
}
