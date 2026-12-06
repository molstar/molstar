/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bands (shell §2.1, Bands), headless: the `band` placement at each edge, the edges a view refuses, the order at an
// edge, and what is saved with the layout (edge, mode, kept size, folded).

import { describe, expect, it } from 'vitest';
import { bandOf, bandsOf, findGroup, validateLayout } from '../layout.js';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id[0].toUpperCase() + id.slice(1),
  icon: 'box',
  render: { mount: () => () => {} },
  moves: true,
  ...extra,
});

/** A track (top or bottom), a scale (every edge), a colour bar (the sides), and Notes in the right column. */
function shell(options: ShellOptions = {}) {
  const s = new ShellModel(options);
  s.setArea(1000, 600);
  s.registerViews([
    view('track', { placements: { offEdge: 'The track reads across: the top or the bottom' } }),
    view('scale', { placements: { edges: ['top', 'bottom', 'left', 'right'] } }),
    view('bar', { placements: { edges: ['left', 'right'] } }),
    view('notes'),
  ]);
  return s;
}

const edges = (s: ShellModel) => bandsOf(s.layout.value).map((b) => `${b.views[0]}@${b.edge}`);

describe('the band placement', () => {
  it('lays a view along each edge it may lie at, out of where it was', () => {
    const s = shell();
    for (const edge of ['top', 'bottom', 'left', 'right'] as const) {
      expect(s.place('scale', 'band', edge)).toEqual({ ok: true, changed: true });
      expect(s.placements.placed('scale')).toEqual({ placement: 'band', side: edge });
      expect(edges(s)).toEqual([`scale@${edge}`]);
    }
    // at its edge already: nothing changes
    expect(s.place('scale', 'band', 'right')).toEqual({ ok: true, changed: false });
    // the right column's view moved into a band leaves its group
    expect(s.place('notes', 'band', 'bottom').ok).toBe(true);
    expect(bandOf(s.layout.value, 'notes')?.edge).toBe('bottom');
    expect(findGroup(s.layout.value, 'right')?.group.views).not.toContain('notes');
  });

  it('takes the first of its edges by default: the top and the bottom unless it names them', () => {
    const s = shell();
    expect(s.place('track', 'band').ok).toBe(true);
    expect(s.placements.placed('track')).toEqual({ placement: 'band', side: 'top' });
    expect(s.place('bar', 'band').ok).toBe(true);
    expect(s.placements.placed('bar')).toEqual({ placement: 'band', side: 'left' });
  });

  it("refuses the other edges with the view's reason, else the shell's, and changes nothing", () => {
    const s = shell();
    s.place('track', 'band', 'top');
    const before = s.layout.value;
    expect(s.place('track', 'band', 'left')).toEqual({
      ok: false,
      reason: 'The track reads across: the top or the bottom',
    });
    expect(s.place('bar', 'band', 'top')).toEqual({ ok: false, reason: s.labels.notAtEdge('Bar', 'top') });
    expect(s.layout.value).toBe(before);
    // the person's under the lock
    s.locked.set(true);
    expect(s.place('scale', 'band', 'top', { by: 'person' })).toEqual({ ok: false, reason: s.labels.layoutLocked });
  });

  it('hides a band in place (off) and puts it back at its edge', () => {
    const s = shell();
    s.place('scale', 'band', 'left');
    expect(s.place('scale', 'off').ok).toBe(true);
    expect(s.placements.placed('scale').placement).toBe('off');
    expect(bandOf(s.layout.value, 'scale')?.edge).toBe('left');
    s.show('scale', { by: 'person' });
    expect(s.placements.placed('scale')).toEqual({ placement: 'band', side: 'left' });
  });

  it('places a view whose home is a band at its first edge when it is shown, and out of the layout when closed', () => {
    const s = shell();
    s.registerViews([view('ruler', { home: 'band', placements: { edges: ['bottom'] } })]);
    expect(bandOf(s.layout.value, 'ruler')).toBeUndefined();
    s.show('ruler');
    expect(s.placements.placed('ruler')).toEqual({ placement: 'band', side: 'bottom' });
    s.close('ruler');
    expect(bandOf(s.layout.value, 'ruler')).toBeUndefined();
  });
});

describe('the order at an edge', () => {
  it('stacks bands at one edge in their order, the first nearest the edge; a moved band goes last', () => {
    const s = shell();
    s.place('track', 'band', 'top');
    s.place('scale', 'band', 'top');
    expect(edges(s)).toEqual(['track@top', 'scale@top']);
    s.place('track', 'band', 'bottom');
    s.place('track', 'band', 'top');
    expect(edges(s)).toEqual(['scale@top', 'track@top']);
  });

  it('moves a band one step nearer its edge, past bands at other edges', () => {
    const s = shell();
    s.place('track', 'band', 'top');
    s.place('bar', 'band', 'right');
    s.place('scale', 'band', 'top');
    s.bands.nearer('scale', { by: 'person' });
    expect(edges(s)).toEqual(['scale@top', 'track@top', 'bar@right']);
    // the nearest already: nothing changes
    const before = s.layout.value;
    s.bands.nearer('scale', { by: 'person' });
    expect(s.layout.value).toBe(before);
  });
});

describe('saved with the layout', () => {
  it('keeps the edge, the mode, the kept size and the fold through save and restore', () => {
    const s = shell();
    s.place('track', 'band', 'top');
    s.place('bar', 'band', 'right');
    s.bands.setMode('bar', 'push', { by: 'person' });
    expect(s.bands.modeOf('bar')).toBe('push');
    expect(s.bands.modeOf('track')).toBe('over');
    const saved = JSON.parse(JSON.stringify(s.save()));
    const main = saved.root.kind === 'main' ? saved.root : saved.root.children.find((c: any) => c.kind === 'main');
    main.bands[0] = { ...main.bands[0], size: 70, folded: true };
    const t = shell();
    expect(t.restore(saved)).toBe(true);
    expect(edges(t)).toEqual(['track@top', 'bar@right']);
    expect(t.bands.of('track')).toMatchObject({ size: 70, folded: true });
    expect(t.bands.modeOf('bar')).toBe('push');
  });

  it('refuses a stored band of a wrong shape', () => {
    const s = shell();
    s.place('track', 'band', 'top');
    const saved = JSON.parse(JSON.stringify(s.save()));
    const main = saved.root.kind === 'main' ? saved.root : saved.root.children.find((c: any) => c.kind === 'main');
    expect(validateLayout(saved)).toBeDefined();
    main.bands[0].edge = 'middle';
    expect(validateLayout(saved)).toBeUndefined();
  });

  it("keeps a band's mode when it moves to another edge, its kept size only along the same axis", () => {
    const s = shell();
    s.move('scale', { kind: 'band', edge: 'top', size: 50 });
    s.bands.setMode('scale', 'push');
    s.place('scale', 'band', 'bottom');
    expect(s.bands.of('scale')).toMatchObject({ edge: 'bottom', size: 50, mode: 'push' });
    s.place('scale', 'band', 'left');
    expect(s.bands.of('scale')?.size).toBeUndefined();
    expect(s.bands.modeOf('scale')).toBe('push');
  });
});
