/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What an app docked `beside` keeps (shell §2.1): its placements beside the content, its maximize (a `replace`), its
// grid over the main area, a band's `region.size` as px, the content's share. Pinned as they stand, so the options a
// view opts into (a card over the content, a replace keeping the content's chrome, a size by side) change none of it.

import { describe, expect, it } from 'vitest';
import { findView, type LayoutNode, mainNode } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id[0].toUpperCase() + id.slice(1),
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

/** A shell docked beside: a column at the left, stage views, a band with its size as px. */
function shell() {
  const s = new ShellModel({ parts: standardParts(), moves: 'all', sizes: { left: 200, right: 220 } });
  s.setArea(1000, 600);
  s.registerViews([
    view('files', { home: 'left' }),
    view('chart'),
    view('plot', { home: 'stage' }),
    view('map', { home: 'stage' }),
    view('notes', { home: 'stage' }),
    view('track', { home: 'band', region: { size: 48 } }),
  ]);
  return s;
}

const sizeOf = (s: ShellModel, ref: string) => findView(s.layout.value, ref)!.group.size;

describe('docked beside, as it stands', () => {
  it('beside takes 40 % of the main area at its side; the content keeps the rest', () => {
    const s = shell();
    expect(s.place('plot', 'beside', 'right')).toEqual({ ok: true, changed: true });
    expect(sizeOf(s, 'plot')).toBe(400);
    expect(s.contentRect.value).toEqual({ x: 0, y: 0, width: 600, height: 600 });
    s.place('plot', 'beside', 'bottom');
    expect(sizeOf(s, 'plot')).toBe(240);
    expect(s.contentRect.value).toEqual({ x: 0, y: 0, width: 1000, height: 360 });
  });

  it('replace is the maximize of the view’s pane; off gives the content back', () => {
    const s = shell();
    s.place('plot', 'replace');
    expect(s.maximized.value).toBe('plot');
    expect(s.placements.placementOf('plot')).toBe('replace');
    expect(s.contentRect.value).toEqual(s.free.value);
    s.place('plot', 'off');
    expect(s.maximized.value).toBeUndefined();
    expect(s.placements.placementOf('plot')).toBe('off');
  });

  it('a grid is even over the main area, the content first', () => {
    const s = shell();
    s.place('plot', 'beside', 'right');
    s.place('map', 'beside', 'right');
    s.place('notes', 'beside', 'right');
    s.arrangeGrid();
    const root = mainNode(s.layout.value).root as LayoutNode & { kind: 'split' };
    expect(root.grid).toBe(true);
    const columns = root.children as (LayoutNode & { kind: 'split'; size?: number })[];
    // the node that takes the rest keeps no size: the second column, and the second cell of each
    expect(columns.map((c) => c.size)).toEqual([undefined, 500]);
    expect(columns.map((c) => (c.children as readonly { size?: number }[])[1].size)).toEqual([300, 300]);
    expect(columns[0].children[0].kind).toBe('content');
  });

  it('a band’s region.size (px) is its size before it measures its content', () => {
    const s = shell();
    s.show('track');
    expect(s.contentRect.value).toEqual({ x: 0, y: 48, width: 1000, height: 552 });
  });
});
