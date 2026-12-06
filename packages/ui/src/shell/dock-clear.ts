/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { DockZone } from './dock-targets.js';
import type { Rect } from './layout.js';

// The guides keep clear of the stage's chrome (shell §3.10, docking L3): a compass or an edge guide that would lie on a
// tool's chip, a toolbar's button or any other control the stage draws over its canvas is moved off it, as a cluster (a
// compass keeps its cross) the shortest way that clears every control and stays in its area. Run once at a drag's start,
// on the zones' guides only: hit areas and previews stay where they are (a guide is hit before any area, so a drop
// aimed at it still lands on its own target).

/** The space kept between a guide and a control (px). */
export const ClearGapPx = 4;

const hits = (a: Rect, b: Rect, gap: number) =>
  a.x < b.x + b.width + gap && b.x < a.x + a.width + gap && a.y < b.y + b.height + gap && b.y < a.y + a.height + gap;

const inside = (r: Rect, area: Rect) =>
  r.x >= area.x && r.y >= area.y && r.x + r.width <= area.x + area.width && r.y + r.height <= area.y + area.height;

/**
 * The shortest shift (`dx`, `dy`) of `guides` that clears every rect of `avoid`, keeps them in `area` and passes `allowed`
 * (asked of each shifted guide), along the axes named; none when they are clear already, or no shift clears them (they
 * stay: a guide on a control beats no guide). The shifts tried put the cluster's edge a gap past each control's edge, on
 * each axis, and every pair of them: a shift off one control that lands on the next goes on past it.
 */
export function clearShift(
  guides: readonly Rect[],
  avoid: readonly Rect[],
  area: Rect,
  axes: 'both' | 'x' | 'y' = 'both',
  allowed?: (r: Rect) => boolean,
): { dx: number; dy: number } | undefined {
  const bad = (dx: number, dy: number) => {
    for (const g of guides) {
      const m = { x: g.x + dx, y: g.y + dy, width: g.width, height: g.height };
      if (!inside(m, area)) return true;
      for (const a of avoid) if (hits(m, a, ClearGapPx)) return true;
      if ((dx !== 0 || dy !== 0) && allowed && !allowed(m)) return true;
    }
    return false;
  };
  if (!bad(0, 0)) return undefined;
  let x0 = Infinity;
  let y0 = Infinity;
  let x1 = -Infinity;
  let y1 = -Infinity;
  for (const g of guides) {
    x0 = Math.min(x0, g.x);
    y0 = Math.min(y0, g.y);
    x1 = Math.max(x1, g.x + g.width);
    y1 = Math.max(y1, g.y + g.height);
  }
  const xs = [0];
  const ys = [0];
  for (const a of avoid) {
    if (axes !== 'y') xs.push(a.x - ClearGapPx - x1, a.x + a.width + ClearGapPx - x0);
    if (axes !== 'x') ys.push(a.y - ClearGapPx - y1, a.y + a.height + ClearGapPx - y0);
  }
  let best: { dx: number; dy: number } | undefined;
  let cost = Infinity;
  for (const dx of xs)
    for (const dy of ys) {
      const c = Math.abs(dx) + Math.abs(dy);
      if (c < cost && !bad(dx, dy)) {
        best = { dx, dy };
        cost = c;
      }
    }
  return best;
}

/**
 * The zones with their guides moved clear of `avoid` (docking L3): each compass (the zones of one `owner`) as one
 * cluster inside its `area(owner)`, each edge guide alone along its edge inside the shell. A shifted guide stays hit
 * as a guide is: every point of it has its own compass's area under it (no edge band, tab strip, window or other
 * group's area: `hitZone` takes a compass guide only there), and it meets no edge guide. A compass larger than its area
 * spills over it anyway: it is shifted inside the shell, clear of the controls. The rail's slot stays.
 */
export function clearGuides(
  zones: DockZone[],
  avoid: readonly Rect[],
  shell: Rect,
  area: (owner: string) => Rect | undefined,
  /** Whose compass's area is under a point (`compassAt` of `zones`). */
  ownerAt: (x: number, y: number) => string | undefined,
): void {
  if (avoid.length === 0) return;
  const owners = new Set<string>();
  for (const z of zones) if (z.guide && z.owner !== undefined) owners.add(z.owner);
  const fixed = zones.filter((z) => z.guide && z.owner === undefined).map((z) => z.guide!);
  for (const owner of owners) {
    const own = area(owner);
    if (!own) continue;
    const idx: number[] = [];
    zones.forEach((z, i) => {
      if (z.guide && z.owner === owner) idx.push(i);
    });
    const guides = idx.map((i) => zones[i].guide!);
    const keeps = (r: Rect) =>
      !fixed.some((f) => hits(r, f, 0)) &&
      [r.x + 1, r.x + r.width / 2, r.x + r.width - 1].every((px) =>
        [r.y + 1, r.y + r.height / 2, r.y + r.height - 1].every((py) => ownerAt(px, py) === owner),
      );
    let s = clearShift(guides, avoid, own, 'both', keeps);
    if (!s) {
      // larger than its area (it spills over it already): inside the shell, clear of the controls
      const b = bounds(guides);
      if (b.width > own.width || b.height > own.height)
        s = clearShift(guides, avoid, shell, 'both', (r) => !fixed.some((f) => hits(r, f, 0)));
    }
    if (s) for (const i of idx) zones[i] = { ...zones[i], guide: moved(zones[i].guide!, s.dx, s.dy) };
  }
  zones.forEach((z, i) => {
    if (!z.guide || z.owner !== undefined || !z.pictogram?.startsWith('edge-')) return;
    const s = clearShift([z.guide], avoid, shell, z.pictogram === 'edge-bottom' ? 'x' : 'y');
    if (s) zones[i] = { ...z, guide: moved(z.guide, s.dx, s.dy) };
  });
}

function bounds(rs: readonly Rect[]): Rect {
  let x0 = Infinity;
  let y0 = Infinity;
  let x1 = -Infinity;
  let y1 = -Infinity;
  for (const r of rs) {
    x0 = Math.min(x0, r.x);
    y0 = Math.min(y0, r.y);
    x1 = Math.max(x1, r.x + r.width);
    y1 = Math.max(y1, r.y + r.height);
  }
  return { x: x0, y: y0, width: x1 - x0, height: y1 - y0 };
}

const moved = (r: Rect, dx: number, dy: number): Rect => ({
  x: r.x + dx,
  y: r.y + dy,
  width: r.width,
  height: r.height,
});
