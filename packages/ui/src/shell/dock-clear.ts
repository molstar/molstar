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
 * The shortest shift (`dx`, `dy`) of `guides` that clears every rect of `avoid` and keeps them in `area`, along the
 * axes named; none when they are clear already, or no shift clears them (they stay: a guide on a control beats no guide).
 */
export function clearShift(
  guides: readonly Rect[],
  avoid: readonly Rect[],
  area: Rect,
  axes: 'both' | 'x' | 'y' = 'both',
): { dx: number; dy: number } | undefined {
  const bad = (dx: number, dy: number) => {
    for (const g of guides) {
      const m = { x: g.x + dx, y: g.y + dy, width: g.width, height: g.height };
      if (!inside(m, area)) return true;
      for (const a of avoid) if (hits(m, a, ClearGapPx)) return true;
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
  let best: { dx: number; dy: number } | undefined;
  let cost = Infinity;
  const offer = (dx: number, dy: number) => {
    const c = Math.abs(dx) + Math.abs(dy);
    if (c < cost && !bad(dx, dy)) {
      best = { dx, dy };
      cost = c;
    }
  };
  for (const a of avoid) {
    if (!guides.some((g) => hits(g, a, ClearGapPx))) continue;
    if (axes !== 'y') {
      offer(a.x - ClearGapPx - x1, 0);
      offer(a.x + a.width + ClearGapPx - x0, 0);
    }
    if (axes !== 'x') {
      offer(0, a.y - ClearGapPx - y1);
      offer(0, a.y + a.height + ClearGapPx - y0);
    }
  }
  return best;
}

/**
 * The zones with their guides moved clear of `avoid` (docking L3): each compass (the zones of one `owner`) as one
 * cluster inside its `area(owner)`, each edge guide alone along its edge inside the shell. The rail's slot stays (it is
 * the rail's, never the stage's).
 */
export function clearGuides(
  zones: DockZone[],
  avoid: readonly Rect[],
  shell: Rect,
  area: (owner: string) => Rect | undefined,
): void {
  if (avoid.length === 0) return;
  const owners = new Set<string>();
  for (const z of zones) if (z.guide && z.owner !== undefined) owners.add(z.owner);
  for (const owner of owners) {
    const own = area(owner);
    if (!own) continue;
    const idx: number[] = [];
    zones.forEach((z, i) => {
      if (z.guide && z.owner === owner) idx.push(i);
    });
    const s = clearShift(
      idx.map((i) => zones[i].guide!),
      avoid,
      own,
    );
    if (s) for (const i of idx) zones[i] = { ...zones[i], guide: moved(zones[i].guide!, s.dx, s.dy) };
  }
  zones.forEach((z, i) => {
    if (!z.guide || z.owner !== undefined || !z.pictogram?.startsWith('edge-')) return;
    const s = clearShift([z.guide], avoid, shell, z.pictogram === 'edge-bottom' ? 'x' : 'y');
    if (s) zones[i] = { ...z, guide: moved(z.guide, s.dx, s.dy) };
  });
}

const moved = (r: Rect, dx: number, dy: number): Rect => ({
  x: r.x + dx,
  y: r.y + dy,
  width: r.width,
  height: r.height,
});
