/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Volume mock's stand-in for the canvas: a fake molecule (dots along a helix) with the density around it drawn by
// each representation (rings per surface: higher level, smaller surface; dots dashed), a transfer function (a gradient
// per blob) or a slice (a window of the map), clipped to the streaming radius when the density is streamed. Data colors are the levels' and
// the curve's own; the rest is tokens.

import { colorToHex } from '@molstar/ui/components/color/color-picker';
import { sigmaOf } from '@molstar/ui/components/histogram/histogram';
import { transferColorAt } from '@molstar/ui/components/transfer-function/transfer-function';
import { watch } from '@molstar/ui/dom';
import { StatusLine } from '@molstar/ui/status/status-line';
import { type Repr, sampleList, type VolumeData, type VolumeMock } from './volume-model.js';

const W = 480;
const H = 320;
const CX = W / 2;
const CY = H / 2;
/** Pixels of the fake canvas per ångström (the streaming radius). */
const PxPerAngstrom = 14;

const atoms = Array.from({ length: 14 }, (_, i) => ({
  x: 86 + i * 24.5,
  y: CY + 54 * Math.sin(i * 0.72) + (i % 2) * 6,
}));
/** Where a difference map's peaks sit: a few atoms (the + level above its mean, the − level below it). */
const plusAt = [3, 9];
const minusAt = [6];

/** A blob's radius for a level at `sigma` from the mean (higher: smaller). */
const radiusOf = (sigma: number) => Math.max(4, Math.min(60, 38 * Math.exp(-0.35 * (Math.abs(sigma) - 1))));

function alphaAt(points: Repr['points'], x: number): number {
  if (!points.length || x < points[0].x || x > points[points.length - 1].x) return 0;
  for (let i = 1; i < points.length; i++) {
    const a = points[i - 1];
    const b = points[i];
    if (x <= b.x) return a.alpha + (b.alpha - a.alpha) * (b.x > a.x ? (x - a.x) / (b.x - a.x) : 1);
  }
  return 0;
}

/** One representation's drawing: rings per atom for a surface (dashed for dots), a gradient for a direct volume. */
function draw(v: VolumeData, r: Repr): string {
  const out: string[] = [];
  const alpha = (r.params.alpha as number | undefined) ?? 1;
  if (r.type === 'direct-volume') {
    const pts = r.points;
    const stops = [0, 0.25, 0.5, 0.75, 1].map((t) => {
      const x = v.stats.mean + v.stats.sigma * 6 * (1 - t);
      return `<stop offset="${t}" stop-color="${colorToHex(transferColorAt(pts, x))}" stop-opacity="${Math.min(1, alphaAt(pts, x) * 4 * alpha).toFixed(2)}"/>`;
    });
    out.push(`<radialGradient id="vol-g-${r.id}">${stops.join('')}</radialGradient>`);
    const at = v.kind === 'difference' ? plusAt : atoms.map((_, i) => i);
    for (const i of at) out.push(`<circle cx="${atoms[i].x}" cy="${atoms[i].y}" r="38" fill="url(#vol-g-${r.id})"/>`);
    return out.join('');
  }
  const s = sigmaOf(r.value, v.stats);
  const at = v.kind === 'difference' ? (s >= 0 ? plusAt : minusAt) : atoms.map((_, i) => i);
  const rad = radiusOf(s);
  // The theme: Uniform is the level's color; Volume Value colors the surface by its value along the list.
  const list = (r.color.params.colorList as { colors: readonly (number | [number, number])[] } | undefined)?.colors;
  const c =
    r.color.name === 'uniform'
      ? (r.color.params.value as number)
      : list
        ? sampleList(list, (r.value - v.stats.min) / (v.stats.max - v.stats.min || 1))
        : 0x808080;
  const color = colorToHex(c);
  const dash = r.type === 'dot' ? '1 4' : '3 2';
  for (const i of at) {
    out.push(
      `<circle cx="${atoms[i].x}" cy="${atoms[i].y}" r="${rad.toFixed(1)}" fill="${color}" fill-opacity="${(r.type === 'dot' ? 0 : 0.16 * alpha).toFixed(2)}" stroke="${color}" stroke-opacity="${alpha.toFixed(2)}" stroke-width="1.5" stroke-dasharray="${dash}"/>`,
    );
  }
  return out.join('');
}

function picture(m: VolumeMock): string {
  const parts: string[] = [];
  const s = m.streaming.value;
  const hidden = m.hidden.value;
  const r = s.radius * PxPerAngstrom;
  const off = m.streamed && (s.view === 'off' || hidden.has('density') || m.phase.value !== 'ready');
  if (!off) {
    const layer: string[] = [];
    // The slice's plane: a band across the picture along X or Y moved by its position, a window for Z (fake data).
    let slice = false;
    let sliceRect = `x="${CX - 110}" y="${CY - 60}" width="220" height="120"`;
    for (const v of m.shownVolumes()) {
      if (hidden.has(v.id)) continue;
      for (const x of m.reprs.value) {
        if (x.volume !== v.id || !x.visible) continue;
        if (x.type === 'slice') {
          slice = true;
          const d = x.params.dimension as { name: string; params: number } | undefined;
          const axis = d && ['x', 'y', 'z'].includes(d.name) ? d.name : 'x';
          const n = v.grid[axis === 'x' ? 0 : axis === 'y' ? 1 : 2];
          const f = d && d.name === axis ? d.params / Math.max(1, n - 1) : 0;
          if (axis === 'x') sliceRect = `x="${Math.round(40 + f * (W - 104))}" y="20" width="24" height="${H - 40}"`;
          else if (axis === 'y')
            sliceRect = `x="20" y="${Math.round(20 + f * (H - 64))}" width="${W - 40}" height="24"`;
          layer.push(
            `<g clip-path="url(#vol-slice)">${draw(v, { ...x, type: 'direct-volume', points: slicePoints(v) })}</g>`,
          );
        } else layer.push(draw(v, x));
      }
    }
    const clip = m.streamed ? `<clipPath id="vol-clip"><circle cx="${CX}" cy="${CY}" r="${r}"/></clipPath>` : '';
    parts.push(
      `<defs>${clip}<clipPath id="vol-slice"><rect ${sliceRect} rx="4"/></clipPath></defs>`,
      `<g ${m.streamed ? 'clip-path="url(#vol-clip)"' : ''}>${layer.join('')}</g>`,
    );
    if (slice) {
      parts.push(
        `<rect x="${CX - 110}" y="${CY - 60}" width="220" height="120" rx="4" fill="none" style="stroke: var(--msui-text-subtle)" stroke-width="1"/>`,
      );
    }
  }
  if (m.streamed && s.view !== 'off') {
    parts.push(
      `<circle cx="${CX}" cy="${CY}" r="${r}" fill="none" stroke-width="1" stroke-dasharray="2 4" style="stroke: var(--msui-text-subtle)"/>`,
    );
  }
  for (const a of atoms) {
    parts.push(`<circle cx="${a.x}" cy="${a.y}" r="3" style="fill: var(--msui-text-muted)"/>`);
  }
  return `<svg viewBox="0 0 ${W} ${H}" width="100%" height="100%" preserveAspectRatio="xMidYMid meet" role="img" aria-label="The map around the molecule">${parts.join('')}</svg>`;
}

/** A slice drawn as a gray ramp of the map's values (the fake canvas only). */
const slicePoints = (v: VolumeData): Repr['points'] => [
  { x: v.stats.mean, alpha: 0.05, color: 0x404040 },
  { x: v.stats.mean + 4 * v.stats.sigma, alpha: 0.25, color: 0xe0e0e0 },
];

/** The canvas stand-in with the stage's status line (a finished action is a toast there). */
export function VolumeStage(props: { mock: VolumeMock }) {
  const { mock: m } = props;
  const host = (<div style="position: absolute; inset: 0;" />) as HTMLElement;
  watch([m.volumes, m.reprs, m.hidden, m.streaming, m.phase], () => {
    host.innerHTML = picture(m);
  });
  return (
    <div style="position: relative; flex: 1; min-width: 0; background: var(--msui-surface-sunken);" data-mock="stage">
      {host}
      <div style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);" data-mock="status">
        <StatusLine status={m.status} />
      </div>
    </div>
  );
}
