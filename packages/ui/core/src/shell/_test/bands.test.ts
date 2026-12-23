/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bands (shell §2.1, Bands), headless: the `band` placement at each edge, the edges a view refuses, the order at an
// edge, and what is saved with the layout (edge, mode, kept size, folded).

import { describe, expect, it } from 'vitest';
import { bandOf, bandsOf, findGroup, MinBandSize, validateLayout } from '../layout.js';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';
import { keyOf, viewIdOf, viewRef } from '../shell-types.js';
import { putBackMenu } from '../view-menu.js';
import { submenuRows } from '../../components/context-menu/context-menu.js';
import { standardParts } from '../standard-parts.js';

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
  const s = new ShellModel({ parts: standardParts(), ...options });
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

  it('a hidden one placed again at its edge shows', () => {
    const s = shell();
    s.place('scale', 'band', 'left');
    s.close('scale');
    expect(s.shows('scale')).toBe(false);
    expect(s.placements.placed('scale').placement).toBe('off');
    expect(s.place('scale', 'band', 'left')).toEqual({ ok: true, changed: true });
    expect(s.shows('scale')).toBe(true);
    expect(s.placements.placed('scale')).toEqual({ placement: 'band', side: 'left' });
    // taken off and moved by an app's own call: the same
    s.place('scale', 'off');
    expect(s.move('scale', { kind: 'band', edge: 'left' })).toBeUndefined();
    expect(s.shows('scale')).toBe(true);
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

  it('places a view whose home is a band at its first edge when shown; not remembered, out of the layout when closed', () => {
    const s = shell();
    s.registerViews([view('ruler', { home: 'band', remember: false, placements: { edges: ['bottom'] } })]);
    expect(bandOf(s.layout.value, 'ruler')).toBeUndefined();
    s.show('ruler');
    expect(s.placements.placed('ruler')).toEqual({ placement: 'band', side: 'bottom' });
    s.close('ruler');
    expect(bandOf(s.layout.value, 'ruler')).toBeUndefined();
  });
});

describe('hidden in place', () => {
  it('Hide keeps a band-home view’s band; Put back returns it with its edge, mode and kept size', () => {
    const s = shell();
    s.registerViews([view('ruler', { home: 'band' })]);
    s.show('ruler');
    s.move('ruler', { kind: 'band', edge: 'bottom' });
    s.bands.setMode('ruler', 'push');
    s.bands.setSize('ruler', 70);
    s.close('ruler', { by: 'person' });
    expect(s.layout.value.hidden).toContain('ruler');
    expect(s.bands.geometry.value.boxes.some((b) => b.ref === 'ruler')).toBe(false);
    const back = putBackMenu(s)!;
    submenuRows(back).find((i) => i.label === 'Put back Ruler')!.run!();
    expect(s.placements.placed('ruler')).toEqual({ placement: 'band', side: 'bottom' });
    expect(s.bands.modeOf('ruler')).toBe('push');
    expect(s.bands.of('ruler')?.size).toBe(70);
  });
});

describe('the content pane told', () => {
  it('its insets cover what the bands over it take (its stage keeps its chrome past them); pushing, none', () => {
    const s = shell();
    s.move('track', { kind: 'band', edge: 'top', size: 50 });
    s.move('bar', { kind: 'band', edge: 'right', size: 30 });
    const insets = s.panePort('content').insets;
    expect(insets.value).toMatchObject({ top: 50, right: 30, bottom: 0, left: 0 });
    s.bands.setMode('track', 'push');
    expect(insets.value).toMatchObject({ top: 0, right: 30 });
    s.bands.fold('bar', true);
    expect(insets.value.right ?? 0).toBe(0);
  });

  it('foldTo app: the app places the folded buttons', () => {
    const s = shell({ band: { foldTo: 'app' } });
    expect(s.bands.foldTo).toBe('app');
  });
});

describe('over or replace and back', () => {
  /** A band-home view at the bottom, pushing, a kept size of 70. */
  function ruler() {
    const s = shell({ moves: 'all' });
    s.registerViews([view('ruler', { home: 'band' })]);
    s.show('ruler');
    s.move('ruler', { kind: 'band', edge: 'bottom' });
    s.bands.setMode('ruler', 'push');
    s.bands.setSize('ruler', 70);
    return s;
  }
  const kept = (s: ShellModel) => [s.placements.placed('ruler'), s.bands.modeOf('ruler'), s.bands.of('ruler')?.size];
  const back = [{ placement: 'band', side: 'bottom' }, 'push', 70];

  it('over: its band kept while it is over; off, shown again, it is back with its edge, mode and kept size', () => {
    const s = ruler();
    s.place('ruler', 'over');
    expect(s.placements.placementOf('ruler')).toBe('over');
    expect(bandOf(s.layout.value, 'ruler')?.edge).toBe('bottom');
    s.place('ruler', 'off');
    s.show('ruler');
    expect(kept(s)).toEqual(back);
  });

  it('replace: off, it goes back to its band (hidden there); laid at its edge again, its mode and size come back', () => {
    const s = ruler();
    s.place('ruler', 'replace');
    expect(s.placements.placementOf('ruler')).toBe('replace');
    s.place('ruler', 'off');
    expect(s.layout.value.hidden).toContain('ruler');
    s.show('ruler');
    expect(kept(s)).toEqual(back);
    s.place('ruler', 'replace');
    s.place('ruler', 'band', 'bottom');
    expect(kept(s)).toEqual(back);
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

  it('nearer among the bands of its mode only: a band over the content never passes a pushing one', () => {
    const s = shell();
    s.place('track', 'band', 'top');
    s.bands.setMode('track', 'push');
    s.place('scale', 'band', 'top');
    expect(s.bands.nearest('scale')).toBe(true);
    const before = s.layout.value;
    s.bands.nearer('scale', { by: 'person' });
    expect(s.layout.value).toBe(before);
    // one of the same mode before it: it passes that one
    s.place('bar', 'band', 'left');
    s.move('bar', { kind: 'band', edge: 'top' });
    expect(s.bands.nearest('bar')).toBe(false);
    s.bands.nearer('bar', { by: 'person' });
    expect(edges(s)).toEqual(['track@top', 'bar@top', 'scale@top']);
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

  it('a stored size of no use (negative, 0) is one line on restore; one past the cap draws at the cap', () => {
    const s = shell();
    s.place('track', 'band', 'top');
    s.place('bar', 'band', 'right');
    const saved = JSON.parse(JSON.stringify(s.save()));
    const main = saved.root.kind === 'main' ? saved.root : saved.root.children.find((c: any) => c.kind === 'main');
    main.bands[0] = { ...main.bands[0], size: -40 };
    main.bands[1] = { ...main.bands[1], size: 0 };
    const t = shell();
    expect(t.restore(saved)).toBe(true);
    expect(t.bands.of('track')?.size).toBe(MinBandSize);
    expect(t.bands.of('bar')?.size).toBe(MinBandSize);
    expect(t.bands.boxOf('track')?.size).toBe(MinBandSize);
    main.bands[0] = { ...main.bands[0], size: 5000 };
    expect(t.restore(saved)).toBe(true);
    expect(t.bands.boxOf('track')?.size).toBe(t.bands.capOf('track'));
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

describe('over or pushing', () => {
  /** A band of a known size: its view's default (`region.size`) before its content is measured. */
  function sized(options: ShellOptions = {}) {
    const s = new ShellModel({ parts: standardParts(), moves: 'all', ...options });
    s.setArea(1000, 600);
    s.registerViews([
      view('track', { region: { size: 60 } }),
      view('scale', { region: { size: 30 }, placements: { edges: ['top', 'bottom', 'left', 'right'] } }),
      view('bar', { region: { size: 50 }, placements: { edges: ['left', 'right'] } }),
      view('plot', { home: 'stage' }),
    ]);
    return s;
  }

  it('over insets the free rectangle by its size; the docked rectangle and the region keep theirs', () => {
    const s = sized();
    s.place('track', 'band', 'top');
    expect(s.bands.modeOf('track')).toBe('over');
    expect(s.free.value).toEqual({ x: 0, y: 60, width: 1000, height: 540 });
    expect(s.freeInsets.value).toEqual({ top: 60, right: 0, bottom: 0, left: 0 });
    expect(s.contentRect.value).toEqual(s.free.value);
    expect(s.bands.docked.value).toEqual({ x: 0, y: 0, width: 1000, height: 600 });
    expect(s.bands.geometry.value.push).toEqual({ top: 0, right: 0, bottom: 0, left: 0 });
    expect(s.bands.boxOf('track')?.rect).toEqual({ x: 0, y: 0, width: 1000, height: 60 });
  });

  it('push frames the main area: a strip around the content and the panes beside it, over bands on the content alone', () => {
    const s = sized();
    s.place('track', 'band', 'top');
    s.bands.setMode('track', 'push');
    expect(s.bands.geometry.value.push).toEqual({ top: 60, right: 0, bottom: 0, left: 0 });
    expect(s.free.value).toEqual({ x: 0, y: 60, width: 1000, height: 540 });
    // a pane beside the content lies inside the frame: under the pushing band, which spans it
    s.place('plot', 'beside', 'right');
    const plot = 400;
    expect(s.contentRect.value).toEqual({ x: 0, y: 60, width: 1000 - plot, height: 540 });
    expect(s.bands.boxOf('track')?.rect).toEqual({ x: 0, y: 0, width: 1000, height: 60 });
    expect(s.paneRects.value.get('plot')).toEqual({ x: 1000 - plot, y: 60, width: plot, height: 540 });
    // one over the content lies on the content alone, inside the frame
    s.place('scale', 'band', 'top');
    expect(s.bands.boxOf('scale')?.rect).toEqual({ x: 0, y: 60, width: 1000 - plot, height: 30 });
    s.place('scale', 'off');
    s.bands.setMode('track', 'over');
    expect(s.contentRect.value).toEqual({ x: 0, y: 60, width: 1000 - plot, height: 540 });
  });

  it('stacks the pushing bands nearer the edge; top and bottom the whole width, the sides the height between', () => {
    const s = sized();
    s.place('track', 'band', 'top');
    s.place('scale', 'band', 'top');
    s.place('bar', 'band', 'right');
    s.bands.setMode('scale', 'push');
    const g = s.bands.geometry.value;
    const box = (r: string) => g.boxes.find((b) => b.ref === r)!.rect;
    // the pushing scale nearest the edge, the track over the content under it
    expect(box('scale')).toEqual({ x: 0, y: 0, width: 1000, height: 30 });
    expect(box('track')).toEqual({ x: 0, y: 30, width: 1000, height: 60 });
    // the bar at the right, the height between the top's bands
    expect(box('bar')).toEqual({ x: 950, y: 90, width: 50, height: 510 });
    expect(s.free.value).toEqual({ x: 0, y: 90, width: 950, height: 510 });
  });

  it('lies inside the docked parts in `over` docking, the docked rectangle less the bands', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all', docking: 'over', sizes: { left: 200 } });
    s.setArea(1000, 600);
    s.registerViews([view('files', { home: 'left' }), view('track', { region: { size: 60 } })]);
    s.place('track', 'band', 'top');
    expect(s.bands.docked.value).toEqual({ x: 200, y: 0, width: 800, height: 600 });
    expect(s.bands.boxOf('track')?.rect).toEqual({ x: 200, y: 0, width: 800, height: 60 });
    expect(s.free.value).toEqual({ x: 200, y: 60, width: 800, height: 540 });
    expect(s.freeInsets.value).toEqual({ top: 60, right: 0, bottom: 0, left: 200 });
  });

  it('takes no room while hidden or absent; the free rectangle back to the docked one (the same object)', () => {
    const s = sized();
    const docked = s.free.value;
    s.place('track', 'band', 'top');
    s.place('track', 'off');
    expect(s.free.value).toBe(docked);
  });
});

describe('the fit', () => {
  function fitted(options: ShellOptions = {}) {
    const s = new ShellModel({ parts: standardParts(), moves: 'all', ...options });
    s.setArea(1000, 600);
    s.registerViews([view('track'), view('bar', { placements: { edges: ['left', 'right'] } })]);
    s.place('track', 'band', 'top');
    return s;
  }
  const size = (s: ShellModel, ref: string) => s.bands.boxOf(ref)?.size;

  it("takes its content's extent, at most `maxShare` of the main area along it (not of what other bands leave)", () => {
    const s = fitted();
    s.bands.setContent('track', 70);
    expect(size(s, 'track')).toBe(70);
    s.bands.setContent('track', 400);
    expect(size(s, 'track')).toBe(240);
    expect(s.bands.capOf('track')).toBe(240);
    // the content larger than the band: it scrolls inside
    expect(s.bands.boxOf('track')?.content).toBe(400);
    s.place('bar', 'band', 'right');
    s.bands.setContent('bar', 900);
    expect(size(s, 'bar')).toBe(400);
    const narrow = fitted({ band: { maxShare: 0.25 } });
    narrow.bands.setContent('track', 400);
    expect(size(narrow, 'track')).toBe(150);
  });

  it('keeps a size the person sets, from one line up to its cap; its content growing no longer grows it', () => {
    const s = fitted();
    s.bands.setContent('track', 70);
    s.bands.setSize('track', 100, { by: 'person' });
    expect(s.bands.of('track')?.size).toBe(100);
    s.bands.setContent('track', 90);
    expect(size(s, 'track')).toBe(100);
    s.bands.setSize('track', 4, { by: 'person' });
    expect(size(s, 'track')).toBe(24);
    s.bands.setSize('track', 5000, { by: 'person' });
    expect(size(s, 'track')).toBe(240);
    // one undo step each
    s.undoLayout();
    expect(size(s, 'track')).toBe(24);
    // the person's not while locked
    s.locked.set(true);
    s.bands.setSize('track', 80, { by: 'person' });
    expect(size(s, 'track')).toBe(24);
  });

  it('fits its content again: the kept size forgotten, unless the view fits itself', () => {
    const s = fitted();
    s.bands.setContent('track', 70);
    s.bands.setSize('track', 120);
    s.bands.fit('track', { by: 'person' });
    expect(s.bands.of('track')?.size).toBeUndefined();
    expect(size(s, 'track')).toBe(70);
    // a view that fits itself (`setFitter`): its own size, the shell's resize of the band
    const undo = s.setFitter('track', () => {
      s.resize(s.bands.of('track')!.id, 55);
      return true;
    });
    s.bands.setSize('track', 120);
    s.bands.fit('track', { by: 'person' });
    expect(size(s, 'track')).toBe(55);
    undo();
  });
});

describe('folded', () => {
  it('takes no room: the free rectangle given back, the band kept at its place, the fold one undo step', () => {
    const s = new ShellModel({ parts: standardParts(), moves: 'all' });
    s.setArea(1000, 600);
    s.registerViews([view('track', { region: { size: 60 } })]);
    const docked = s.free.value;
    s.place('track', 'band', 'top');
    expect(s.free.value.y).toBe(60);
    s.bands.fold('track', true, { by: 'person' });
    expect(s.free.value).toBe(docked);
    expect(s.bands.boxOf('track')).toBeUndefined();
    expect(s.bands.folded()).toEqual(['track']);
    // still placed: a band at its edge, its button in the corner stack (never gone)
    expect(s.placements.placed('track')).toEqual({ placement: 'band', side: 'top' });
    // the fold is a visibility act: the person's while locked too
    s.locked.set(true);
    s.bands.fold('track', false, { by: 'person' });
    expect(s.free.value.y).toBe(60);
    s.locked.set(false);
    s.undoLayout();
    expect(s.bands.folded()).toEqual(['track']);
  });

  it('stacks the folded buttons in the corner the app picks', () => {
    expect(new ShellModel({ parts: standardParts() }).bands.foldTo).toBe('top-right');
    expect(new ShellModel({ parts: standardParts(), band: { foldTo: 'bottom-left' } }).bands.foldTo).toBe(
      'bottom-left',
    );
  });
});

describe('an instance’s ref', () => {
  it('its id and key, the same read again and past the ids kept (`viewIdOf` keeps the ids it sliced)', () => {
    expect(viewIdOf('track')).toBe('track');
    for (let i = 0; i < 1200; i++) {
      const ref = viewRef(`plot${i % 700}`, `k${i}`);
      expect(viewIdOf(ref)).toBe(`plot${i % 700}`);
      expect(viewIdOf(ref)).toBe(`plot${i % 700}`);
      expect(keyOf(ref)).toBe(`k${i}`);
    }
    expect(viewIdOf('a#b#c')).toBe('a');
  });
});
