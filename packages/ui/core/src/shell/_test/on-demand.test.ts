/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// On-demand views (shell §2, hidden views): docked as every panel, hidden until asked for, ✕ back to the view below.

import { describe, expect, it } from 'vitest';
import { findView, railGroup, viewOpen } from '../layout.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { railMenu } from '../view-menu.js';
import { standardParts } from '../standard-parts.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id,
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

function shell() {
  const s = new ShellModel({ parts: standardParts() });
  s.setArea(1000, 700);
  s.registerViews([
    view('home', { order: 0, place: 'head' }),
    view('scene', { order: 1 }),
    view('snapshots', { order: 2 }),
    view('story', { order: 3, onDemand: true }),
    view('plot', { order: 4, onDemand: true }),
    view('settings', { order: 10, place: 'foot' }),
  ]);
  return s;
}

describe('on-demand views (shell §2, hidden views)', () => {
  it('are placed at their home hidden: off the rail until shown', () => {
    const s = shell();
    expect(railGroup(s.layout.value)!.views).toContain('story');
    expect(s.layout.value.hidden).toEqual(['story', 'plot']);
    expect(s.shows('story')).toBe(false);
  });

  it('show docks one in the panel (the rail group), the panel under it kept; another view shown keeps it on the rail', () => {
    const s = shell();
    s.show('scene');
    s.show('plot');
    expect(railGroup(s.layout.value)!.active).toBe('plot');
    expect(viewOpen(s.layout.value, 'plot')).toBe(true);
    expect(s.card.value).toBeUndefined();
    // Settings over the plot: the plot stays shown (on the rail), not closed
    s.show('settings');
    expect(viewOpen(s.layout.value, 'settings')).toBe(true);
    expect(s.shows('plot')).toBe(true);
    expect(viewOpen(s.layout.value, 'plot')).toBe(false);
  });

  it('closed in a pane of the main area, its view below gone: the pane’s group is not folded (it has no fold place)', () => {
    const s = shell();
    s.split('snapshots', 'right');
    const pane = findView(s.layout.value, 'snapshots')!.group.id;
    s.show('story', { target: { kind: 'tab', group: pane } });
    expect(findView(s.layout.value, 'story')!.group.id).toBe(pane);
    s.show('snapshots');
    s.show('story');
    s.close('snapshots');
    s.close('story');
    expect(findView(s.layout.value, 'story')!.group.fold).toBeUndefined();
  });

  it('close goes back to the view it was shown over; with none, the group folds', () => {
    const s = shell();
    s.show('snapshots');
    s.show('story');
    s.close('story');
    expect(s.shows('story')).toBe(false);
    expect(railGroup(s.layout.value)).toMatchObject({ active: 'snapshots' });
    expect(railGroup(s.layout.value)!.fold).toBeUndefined();
    // shown from a folded panel: closing it folds the panel again
    s.fold(railGroup(s.layout.value)!.id);
    s.show('story');
    s.close('story');
    expect(railGroup(s.layout.value)!.fold?.by).toBe('person');
  });

  it('a saved layout leaves them out; a restore and a reset place them hidden', () => {
    const s = shell();
    s.show('plot');
    const saved = s.save();
    expect(findView(saved, 'plot')).toBeUndefined();
    const t = shell();
    expect(t.restore(saved)).toBe(true);
    expect(t.shows('plot')).toBe(false);
    s.resetLayout();
    expect(s.layout.value.hidden).toEqual(['story', 'plot']);
  });

  it("the rail's menu offers no Show for them (they open when asked, not restored by the person)", () => {
    const s = shell();
    s.show('scene');
    s.close('scene');
    const ids = railMenu(s, undefined).map((i) => i.id);
    expect(ids).toContain('show:scene');
    expect(ids).not.toContain('show:story');
  });

  it('a window holding one closes it hidden in the window, where Put back returns it (one close rule)', () => {
    const s = shell();
    s.show('plot');
    s.float('plot');
    s.close('plot');
    expect(findView(s.layout.value, 'plot')?.window).toBeDefined();
    expect(s.shows('plot')).toBe(false);
    s.show('plot');
    expect(findView(s.layout.value, 'plot')?.window).toBeDefined();
    expect(s.shows('plot')).toBe(true);
  });
});
