/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The order a press takes a view's placements in (shell §2.1, Toolbar items; A view's handle: its first placement).

import { describe, expect, it } from 'vitest';
import { placementItem } from '../placement-items.js';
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

describe('a view’s first placement (`placements.first`)', () => {
  it('over first: a press takes over, then beside at its sides, then in place', () => {
    const s = shell(view('crop', { home: 'stage', placements: { first: 'over' } }));
    expect(s.placements.pressTargets('crop')).toEqual([
      { placement: 'over' },
      { placement: 'beside', side: 'right' },
      { placement: 'beside', side: 'left' },
      { placement: 'beside', side: 'bottom' },
      { placement: 'beside', side: 'top' },
      { placement: 'replace' },
    ]);
    expect(s.placements.pressTarget('crop')).toEqual({ placement: 'over' });
  });

  it('in place first; a band first at its first edge', () => {
    const s = shell(
      view('doc', { home: 'stage', placements: { first: 'replace' } }),
      view('strip', { home: 'stage', placements: { first: 'band', edges: ['bottom'] } }),
    );
    expect(s.placements.pressTargets('doc').slice(0, 2)).toEqual([
      { placement: 'replace' },
      { placement: 'beside', side: 'right' },
    ]);
    expect(s.placements.pressTargets('doc').at(-1)).toEqual({ placement: 'over' });
    expect(s.placements.pressTarget('strip')).toEqual({ placement: 'band', side: 'bottom' });
  });

  it('its first refused now: the next it allows; once placed elsewhere, the last comes back first', () => {
    const s = shell(view('crop', { home: 'stage', placements: { first: 'over', refuse: { over: 'Not now' } } }));
    expect(s.placements.pressTarget('crop')).toEqual({ placement: 'beside', side: 'right' });
    const t = shell(view('crop', { home: 'stage', placements: { first: 'over' } }));
    t.place('crop', 'beside', 'left');
    t.place('crop', 'off');
    expect(t.placements.pressTarget('crop')).toEqual({ placement: 'beside', side: 'left' });
    expect(t.placements.pressTargets('crop')[1]).toEqual({ placement: 'over' });
  });

  it('the toolbar item’s press takes it', () => {
    const s = shell(view('crop', { home: 'stage', placements: { first: 'over' } }));
    placementItem(s, 'crop').run!(undefined as never);
    expect(s.placements.placementOf('crop')).toBe('over');
  });
});
