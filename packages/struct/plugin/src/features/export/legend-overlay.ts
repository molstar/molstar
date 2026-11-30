/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Legend overlay drawn into an exported image and a video's frames (plugin › Canvas › Image, Overlays): the
// legends of the themes in use (`lookMenu.legends`, what the canvas's corner shows), a panel in the top-right corner
// (top-left, mirrored, right to left: the document's direction), each legend's title and its entries: a categorical
// legend's swatches and labels (at most `MaxItems`), a gradient's ramp with its first and last labels at its ends. The
// swatches, ramps and the panel are written into the RGBA pixels (headless too); the words through a 2D canvas where
// the platform has one (`OffscreenCanvas`), else the colors alone.

import type { Legend } from '../look/themes.js';

/** A legend to draw: its title and entries. */
export interface ImageLegend {
  readonly label: string;
  readonly legend: Legend;
}

/** The entries a legend shows at most (the canvas corner's). */
export const MaxItems = 12;

interface Box {
  readonly x: number;
  readonly y: number;
  readonly w: number;
  readonly h: number;
}

/** A row of the panel: a legend's title, a swatch and its label, a gradient's ramp, or its end labels. */
export interface LegendRow {
  readonly kind: 'title' | 'item' | 'ramp' | 'ends';
  readonly text: string;
  readonly color?: number;
  /** A ramp's colors, evenly spaced; an `ends` row's last label (`text` its first). */
  readonly colors?: readonly number[];
  readonly end?: string;
  readonly y: number;
}

/** Whether the document reads right to left (none headless: left to right). */
function documentRtl(): boolean {
  const d = (globalThis as { document?: { documentElement?: { dir?: string }; dir?: string } }).document;
  return (d?.documentElement?.dir || d?.dir) === 'rtl';
}

/**
 * The panel's layout for a `width` × `height` picture: its box (the top-right corner, top-left with `rtl`), each row's
 * place (a title, a swatch, a gradient's ramp and its end labels).
 */
export function legendLayout(width: number, height: number, legends: readonly ImageLegend[], rtl = false) {
  const unit = Math.max(8, Math.round(Math.min(width, height) / 40));
  const pad = Math.round(unit / 2);
  const textW = unit * 8;
  const rows: LegendRow[] = [];
  let y = pad;
  for (const l of legends) {
    rows.push({ kind: 'title', text: l.label, y });
    y += unit + pad;
    const items = l.legend.items;
    if (l.legend.kind === 'gradient' && items.length > 1) {
      rows.push({ kind: 'ramp', text: '', colors: items.map((i) => i.color), y });
      y += unit + Math.round(pad / 2);
      rows.push({ kind: 'ends', text: items[0].label, end: items[items.length - 1].label, y });
      y += unit + Math.round(pad / 2);
    } else {
      for (const item of items.slice(0, MaxItems)) {
        rows.push({ kind: 'item', text: item.label, color: item.color, y });
        y += unit + Math.round(pad / 2);
      }
    }
    y += pad;
  }
  const w = Math.min(width, pad * 3 + unit + textW);
  const h = Math.min(height, y);
  const margin = Math.round(unit / 2);
  const panel: Box = {
    x: rtl ? Math.min(margin, Math.max(0, width - w)) : Math.max(0, width - w - margin),
    y: margin,
    w,
    h,
  };
  return { unit, pad, panel, rows, rtl };
}

/** `pixels` (`width` × `height` RGBA) with the legends drawn over their top-right corner; the same array, written. */
export function drawLegends(
  pixels: Uint8Array,
  width: number,
  height: number,
  legends: readonly ImageLegend[],
  rtl = documentRtl(),
): Uint8Array {
  const shown = legends.filter((l) => l.legend.items.length);
  if (!shown.length) return pixels;
  const { unit, pad, panel, rows } = legendLayout(width, height, shown, rtl);
  // the panel: a light ground over what is drawn, so the words read on any background
  blend(pixels, width, height, panel, 0xffffff, 0.85);
  for (const r of rows) {
    if (r.kind === 'item' && r.color !== undefined) {
      // the swatch at the start of its row: the left, the right mirrored
      const x = rtl ? panel.x + panel.w - pad - unit : panel.x + pad;
      fill(pixels, width, height, { x, y: panel.y + r.y, w: unit, h: unit }, r.color);
    } else if (r.kind === 'ramp' && r.colors) {
      ramp(pixels, width, height, { x: panel.x + pad, y: panel.y + r.y, w: panel.w - 2 * pad, h: unit }, r.colors, rtl);
    }
  }
  words(pixels, width, height, rows, panel, unit, pad, rtl);
  return pixels;
}

/** A gradient's colors across a box, evenly spaced (from the right, mirrored). */
function ramp(px: Uint8Array, w: number, h: number, b: Box, colors: readonly number[], rtl: boolean) {
  const n = colors.length - 1;
  for (let i = 0; i < b.w; i++) {
    const t = b.w > 1 ? (rtl ? b.w - 1 - i : i) / (b.w - 1) : 0;
    const k = Math.min(n - 1, Math.floor(t * n));
    const f = t * n - k;
    const a = colors[k];
    const c = colors[k + 1];
    const mix = (s: number) => Math.round(((a >> s) & 255) * (1 - f) + ((c >> s) & 255) * f);
    fill(px, w, h, { x: b.x + i, y: b.y, w: 1, h: b.h }, (mix(16) << 16) | (mix(8) << 8) | mix(0));
  }
}

function fill(px: Uint8Array, w: number, h: number, b: Box, color: number) {
  blend(px, w, h, b, color, 1);
}

function blend(px: Uint8Array, w: number, h: number, b: Box, color: number, alpha: number) {
  const r = (color >> 16) & 255;
  const g = (color >> 8) & 255;
  const bl = color & 255;
  const x1 = Math.min(w, b.x + b.w);
  const y1 = Math.min(h, b.y + b.h);
  for (let y = Math.max(0, b.y); y < y1; y++)
    for (let x = Math.max(0, b.x); x < x1; x++) {
      const o = (y * w + x) * 4;
      px[o] = Math.round(px[o] * (1 - alpha) + r * alpha);
      px[o + 1] = Math.round(px[o + 1] * (1 - alpha) + g * alpha);
      px[o + 2] = Math.round(px[o + 2] * (1 - alpha) + bl * alpha);
      px[o + 3] = Math.max(px[o + 3], Math.round(255 * alpha));
    }
}

/** The titles and labels through a 2D canvas, where the platform has one (a browser, a worker). */
function words(
  px: Uint8Array,
  w: number,
  h: number,
  rows: readonly LegendRow[],
  panel: Box,
  unit: number,
  pad: number,
  rtl: boolean,
) {
  const Offscreen = (globalThis as { OffscreenCanvas?: new (w: number, h: number) => OffscreenCanvas }).OffscreenCanvas;
  if (!Offscreen) return;
  const canvas = new Offscreen(panel.w, panel.h);
  const g = canvas.getContext('2d') as OffscreenCanvasRenderingContext2D | null;
  if (!g) return;
  g.textBaseline = 'middle';
  g.fillStyle = '#222222';
  g.direction = rtl ? 'rtl' : 'ltr';
  // `start` and `end` follow the direction: a row's text from its start edge, mirrored right to left
  const at = (inset: number) => (rtl ? panel.w - inset : inset);
  for (const r of rows) {
    if (r.kind === 'ramp') continue;
    g.font = `${r.kind === 'title' ? '600 ' : ''}${Math.round(unit * 0.8)}px sans-serif`;
    const y = r.y + unit / 2;
    if (r.kind === 'ends') {
      const half = (panel.w - 2 * pad) / 2;
      g.textAlign = 'start';
      g.fillText(r.text, at(pad), y, half);
      g.textAlign = 'end';
      g.fillText(r.end ?? '', at(panel.w - pad), y, half);
      continue;
    }
    const inset = r.kind === 'title' ? pad : pad * 2 + unit;
    g.textAlign = 'start';
    g.fillText(r.text, at(inset), y, panel.w - inset - pad);
  }
  const text = g.getImageData(0, 0, panel.w, panel.h).data;
  // the words' pixels laid over the panel by their alpha
  for (let y = 0; y < panel.h; y++)
    for (let x = 0; x < panel.w; x++) {
      const a = text[(y * panel.w + x) * 4 + 3] / 255;
      if (!a) continue;
      const X = panel.x + x;
      const Y = panel.y + y;
      if (X >= w || Y >= h) continue;
      const o = (Y * w + X) * 4;
      const t = (y * panel.w + x) * 4;
      for (let c = 0; c < 3; c++) px[o + c] = Math.round(px[o + c] * (1 - a) + text[t + c] * a);
    }
}
