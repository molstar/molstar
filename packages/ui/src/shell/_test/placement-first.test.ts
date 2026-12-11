/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The order a press takes a view's placements in (shell §2.1, Toolbar items; A view's handle: its first placement).

import { describe, expect, it } from 'vitest';
import { ShellModel, type ShellViewDef } from '../shell-model.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id[0].toUpperCase() + id.slice(1),
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

function shell(...views: ShellViewDef[]) {
  const s = new ShellModel({ moves: 'all', sizes: { left: 200, right: 220 } });
  s.setArea(1000, 600);
  s.registerViews([view('files', { home: 'left' }), ...views]);
  return s;
}

describe('a press’s order', () => {
  it('by default: beside at the view’s first side, its other sides, then over, then in place', () => {
    const s = shell(view('plot', { home: 'stage', region: { side: 'bottom' } }));
    expect(s.placements.pressTargets('plot')).toEqual([
      { placement: 'beside', side: 'bottom' },
      { placement: 'beside', side: 'right' },
      { placement: 'beside', side: 'left' },
      { placement: 'beside', side: 'top' },
      { placement: 'over' },
      { placement: 'replace' },
    ]);
  });
});
