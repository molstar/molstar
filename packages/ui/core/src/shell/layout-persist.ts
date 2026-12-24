/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Stored layouts (shell §2, persistence): `validateLayout`. Split from `layout.ts`, which re-exports it all.

import {
  type BandNode,
  type LayoutNode,
  LayoutVersion,
  type ShellLayout,
  type KeptPlace,
  type WindowNode,
} from './layout-types.js';
import { clean, normalize } from './layout-normalize.js';

// ---------------------------------------------------------------------------------------------------------------------
// Stored layouts

/**
 * A stored layout back as a layout, or undefined when it is not one (another version, or any field of a wrong shape or
 * missing: no field is filled in, a stored layout is the value `save` gave or nothing), then normalized (shell §2,
 * persistence). Unknown view refs are kept: a view that registers later lands where it was left.
 */
export function validateLayout(value: unknown): ShellLayout | undefined {
  if (!isObject(value) || value.version !== LayoutVersion) return undefined;
  const { windows, hidden, rail, seq } = value;
  if (!Array.isArray(windows) || !isStrings(hidden) || typeof rail !== 'boolean' || !isNumber(seq)) return undefined;
  const root = validNode(value.root, 0);
  if (!root) return undefined;
  const wins: WindowNode[] = [];
  for (const w of windows) {
    if (!isObject(w) || !isNumber(w.z) || !isObject(w.rect)) return undefined;
    const g = validNode(w.group, 0);
    const { x, y, width, height } = w.rect;
    if (g?.kind !== 'group' || !isNumber(x) || !isNumber(y) || !isNumber(width) || !isNumber(height)) return undefined;
    wins.push({ group: g, rect: { x, y, width, height }, z: w.z });
  }
  const places = validPlaces(value.places);
  return normalize({
    version: LayoutVersion,
    root,
    windows: wins,
    hidden,
    rail,
    seq: Math.max(1, Math.floor(seq)),
    ...(places && { places }),
  });
}

/** Stored places, or none: a bad entry is dropped, not the layout; a rectangle alone is a window's. */
function validPlaces(v: unknown): Record<string, KeptPlace> | undefined {
  if (!isObject(v)) return undefined;
  const out: Record<string, KeptPlace> = {};
  for (const [ref, p] of Object.entries(v)) {
    if (!isObject(p)) continue;
    const r = isObject(p.rect) ? p.rect : p;
    const { x, y, width, height } = r;
    const whole = isNumber(x) && isNumber(y) && isNumber(width) && isNumber(height);
    const place: KeptPlace = clean({
      floating: typeof p.floating === 'boolean' ? p.floating : undefined,
      rect: whole ? { x, y, width, height } : undefined,
      size: isNumber(p.size) ? p.size : undefined,
      ...(Edges.includes(p.edge) && {
        edge: p.edge as KeptPlace['edge'],
        mode: p.mode === 'over' || p.mode === 'push' ? p.mode : undefined,
        at: isNumber(p.at) ? p.at : undefined,
      }),
    });
    if (Object.keys(place).length) out[ref] = place;
  }
  return Object.keys(out).length ? out : undefined;
}

/** A stored node, or undefined when it or anything in it is not of its shape. */
function validNode(v: unknown, depth: number): LayoutNode | undefined {
  if (!isObject(v) || depth > 16) return undefined;
  // The least size is the level's (`normalize`: a pane's and a height's `MinPaneSize`, a docked width's `MinGroupSize`).
  const size = v.size;
  if (size !== undefined && !isNumber(size)) return undefined;
  if (v.kind === 'main') {
    const root = v.root === undefined ? undefined : validNode(v.root, depth + 1);
    if (v.root !== undefined && !root) return undefined;
    const bands = v.bands === undefined ? undefined : validBands(v.bands, depth + 1);
    if (v.bands !== undefined && !bands) return undefined;
    return clean({ kind: 'main' as const, id: 'main' as const, root, bands });
  }
  if (v.kind === 'content') return { kind: 'content', id: 'content' };
  if (typeof v.id !== 'string') return undefined;
  if (v.kind === 'group') {
    const { views, active, fold } = v;
    if (!isStrings(views) || (active !== undefined && typeof active !== 'string')) return undefined;
    if (fold !== undefined && !(isObject(fold) && (fold.by === 'person' || fold.by === 'part' || fold.by === 'shell')))
      return undefined;
    // the shell's fold is never kept (shell §3.3, the crowded rule): read as open
    const by = fold?.by === 'shell' ? undefined : (fold?.by as 'person' | 'part' | undefined);
    const across = typeof v.across === 'number' && v.across > 0 ? Math.round(v.across) : undefined;
    return clean({ kind: 'group' as const, id: v.id, views, active, fold: by && { by }, size, across });
  }
  if (v.kind === 'split' && (v.dir === 'row' || v.dir === 'column') && Array.isArray(v.children)) {
    if (v.grid !== undefined && typeof v.grid !== 'boolean') return undefined;
    const children: LayoutNode[] = [];
    for (const c of v.children) {
      const n = validNode(c, depth + 1);
      if (!n) return undefined;
      children.push(n);
    }
    const grid = v.grid === true ? (true as const) : undefined;
    return clean({ kind: 'split' as const, id: v.id, dir: v.dir as 'row' | 'column', children, size, grid });
  }
  return undefined;
}

const Edges: readonly unknown[] = ['top', 'bottom', 'left', 'right'];

/** Stored bands (shell §2.1, Bands): each a group with its edge, its mode and whether it is folded; else undefined. */
function validBands(v: unknown, depth: number): BandNode[] | undefined {
  if (!Array.isArray(v)) return undefined;
  const out: BandNode[] = [];
  for (const b of v) {
    const g = validNode(b, depth);
    if (g?.kind !== 'group' || !isObject(b) || !Edges.includes(b.edge)) return undefined;
    const { mode, folded } = b;
    if ((mode !== undefined && mode !== 'over' && mode !== 'push') || (folded !== undefined && folded !== true)) {
      return undefined;
    }
    out.push(clean({ ...g, edge: b.edge as BandNode['edge'], mode, folded }) as BandNode);
  }
  return out;
}

function isNumber(v: unknown): v is number {
  return typeof v === 'number' && Number.isFinite(v);
}

function isStrings(v: unknown): v is string[] {
  return Array.isArray(v) && v.every((x) => typeof x === 'string');
}

function isObject(v: unknown): v is Record<string, unknown> {
  return typeof v === 'object' && v !== null && !Array.isArray(v);
}
