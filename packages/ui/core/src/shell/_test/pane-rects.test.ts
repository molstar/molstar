/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Each pane's rectangle (shell §2.1, The panes' rectangles): from the region's tree and the frame around it, never
// measured; the same map while nothing moves.

import { listen } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

function shell(options: ShellOptions = {}) {
  const s = new ShellModel({ parts: standardParts(), moves: 'all', sizes: { left: 200 }, ...options });
  s.setArea(1000, 600);
  s.registerViews([
    view('files', { home: 'left' }),
    view('plot'),
    view('table'),
    view('track', { home: 'band', band: { mode: 'push' }, region: { size: 40 } }),
  ]);
  return s;
}

const rects = (s: ShellModel) => Object.fromEntries(s.paneRects.value);

describe('the panes’ rectangles', () => {
  it('the content alone: the frame', () => {
    const s = shell();
    expect(rects(s)).toEqual({ content: { x: 0, y: 0, width: 1000, height: 600 } });
    s.show('track');
    expect(rects(s)).toEqual({ content: { x: 0, y: 40, width: 1000, height: 560 } });
  });

  it('beside and under one another: each pane by the view it shows, inside the frame and the docked parts', () => {
    const s = shell({ docking: 'over' });
    s.split('plot', 'right', 'content', 300);
    s.split('table', 'bottom', 'plot', 150);
    s.show('track');
    expect(rects(s)).toEqual({
      content: { x: 200, y: 40, width: 500, height: 560 },
      plot: { x: 700, y: 40, width: 300, height: 410 },
      table: { x: 700, y: 450, width: 300, height: 150 },
    });
    expect(s.paneRects.value.get('content')).toEqual(s.contentRect.value);
  });

  it('a pane of hidden views has none; a maximized pane alone, the whole of it; a window none', () => {
    const s = shell();
    s.split('plot', 'right', 'content', 300);
    s.split('table', 'bottom', 'plot', 150);
    s.maximize('table');
    expect(rects(s)).toEqual({ table: { x: 0, y: 0, width: 1000, height: 600 } });
    s.maximize(undefined);
    s.close('plot');
    expect(rects(s)).toEqual({
      content: { x: 0, y: 0, width: 700, height: 600 },
      table: { x: 700, y: 0, width: 300, height: 600 },
    });
    s.float('table');
    expect([...s.paneRects.value.keys()]).toEqual(['content']);
  });

  it('a pushing band takes the panes’ room as a smaller area does: the content keeps its least, given back as it goes', () => {
    const s = shell();
    s.setArea(1000, 800);
    s.registerViews([view('tall', { home: 'band', band: { mode: 'push' }, region: { size: 500 } })]);
    s.split('plot', 'bottom', 'content', 560);
    expect(rects(s).plot).toEqual({ x: 0, y: 240, width: 1000, height: 560 });
    s.show('tall');
    const { content, plot } = rects(s);
    expect(content.y).toBe(320);
    expect(content.height).toBeGreaterThanOrEqual(200);
    expect(plot.y + plot.height).toBe(800);
    // a drag, a move and a restore keep it so
    s.resize(s.paneNode('plot')!, 700);
    expect(rects(s).content.height).toBeGreaterThanOrEqual(200);
    const saved = s.save();
    s.resize(s.paneNode('plot')!, 100);
    s.restore(saved);
    expect(rects(s).plot.y + rects(s).plot.height).toBe(800);
    expect(rects(s).content.height).toBeGreaterThanOrEqual(200);
  });

  it('a band and a pane restored together, or shown in one act, fit; what the band took comes back', () => {
    const tall = [view('tall', { home: 'band', band: { mode: 'push' }, region: { size: 500 } })];
    const made = () => {
      const s = shell();
      s.setArea(1000, 800);
      s.registerViews(tall);
      return s;
    };
    const a = made();
    a.act({ by: 'app' }, () => {
      a.split('plot', 'bottom', 'content', 560);
      a.show('tall');
      a.show('files');
      a.setActivePane('plot');
    });
    const b = made();
    b.restore(a.save());
    for (const s of [a, b]) {
      expect(rects(s).content.height).toBeGreaterThanOrEqual(200);
      expect(rects(s).plot.y + rects(s).plot.height).toBe(800);
      s.bands.fold('tall', true);
      expect(rects(s).plot.height).toBe(560);
    }
  });

  it('what a pushing band took of a pane comes back with its room, and is saved', () => {
    const s = shell();
    s.setArea(1000, 800);
    s.registerViews([view('tall', { home: 'band', band: { mode: 'push' }, region: { size: 500 } })]);
    s.split('plot', 'bottom', 'content', 560);
    const node = s.paneNode('plot')!;
    s.show('tall');
    expect(JSON.stringify(s.save())).toContain('"size":560');
    s.bands.fold('tall', true);
    expect(s.paneNode('plot')).toBe(node);
    expect(rects(s).plot.height).toBe(560);
  });

  it('live, one change a move; a write that moves no pane keeps the map', () => {
    const s = shell();
    s.split('plot', 'right', 'content', 300);
    let told = 0;
    const off = listen(s.paneRects, () => told++);
    const before = s.paneRects.value;
    s.show('files');
    s.select('files');
    s.setActivePane('plot');
    expect(s.paneRects.value).toBe(before);
    expect(told).toBe(0);
    s.resize(s.paneNode('plot')!, 260);
    expect(told).toBe(1);
    expect(s.paneRects.value.get('plot')).toEqual({ x: 740, y: 0, width: 260, height: 600 });
    off();
  });
});
