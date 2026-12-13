/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Views placed on the stage (shell §2.1, Placements), headless: one operation `place` over the region's own, each
// placement and side, at most one `over` and one `replace`, the edge cases (before the area is measured, a refusal
// changes nothing, the over view put back).

import { describe, expect, it, vi } from 'vitest';
import { State } from '@molstar/core/reactive';
import { findView, mainNode } from '../layout.js';
import { placementItem, placementRows } from '../placement-items.js';
import { BesideShare, motionOf, sideOf } from '../placements.js';
import { shellCommands } from '../shell-commands.js';
import { ShellModel, type ShellOptions, type ShellViewDef } from '../shell-model.js';
import { placementViews } from '../_stories/placements.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id[0].toUpperCase() + id.slice(1),
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

/** Files at the left (200 px); Chart and Notes in the right column (220 px); Plot a stage view (placed at show). */
function shell(options: ShellOptions = {}, area = true) {
  const s = new ShellModel({ moves: 'all', sizes: { left: 200, right: 220 }, ...options });
  if (area) s.setArea(1000, 600);
  s.registerViews([
    view('files', { home: 'left' }),
    view('chart'),
    view('notes'),
    view('plot', { home: 'stage' }),
    view('sized', { home: 'stage', region: { side: 'bottom', size: 150 } }),
  ]);
  return s;
}

const groupOf = (s: ShellModel, ref: string) => findView(s.layout.value, ref)!.group;
const sizeOf = (s: ShellModel, ref: string) => groupOf(s, ref).size;

describe('place: beside', () => {
  it('splits the view beside the content at each side, 40 % of the free rectangle along it', () => {
    const s = shell();
    const free = s.free.value;
    expect(s.place('chart', 'beside', 'right')).toEqual({ ok: true, changed: true });
    expect(s.placements.placed('chart')).toEqual({ placement: 'beside', side: 'right' });
    expect(sizeOf(s, 'chart')).toBe(Math.round(BesideShare * free.width));
    for (const side of ['left', 'bottom', 'top'] as const) {
      expect(s.place('chart', 'beside', side).ok).toBe(true);
      expect(s.placements.placed('chart')).toEqual({ placement: 'beside', side });
      const along = side === 'left' ? free.width : free.height;
      expect(sizeOf(s, 'chart')).toBe(Math.round(BesideShare * along));
    }
    // at its side already: nothing changes
    expect(s.place('chart', 'beside', 'top')).toEqual({ ok: true, changed: false });
  });

  it('the side defaults to the view’s first (its `region.side`), else the right; `region.size` wins over the share', () => {
    const s = shell();
    s.place('plot', 'beside');
    expect(s.placements.placed('plot')).toEqual({ placement: 'beside', side: 'right' });
    s.place('sized', 'beside');
    expect(s.placements.placed('sized')).toEqual({ placement: 'beside', side: 'bottom' });
    expect(sizeOf(s, 'sized')).toBe(150);
  });

  it('asked before the main area is measured, it takes its share at the first size', () => {
    const s = shell({}, false);
    s.place('chart', 'beside', 'left');
    expect(s.placements.placementOf('chart')).toBe('beside');
    s.setArea(800, 500);
    expect(sizeOf(s, 'chart')).toBe(Math.round(BesideShare * s.free.value.width));
  });
});

describe('place: replace, over, off', () => {
  it('replace is the maximize of the view’s pane; from off the view comes beside first', () => {
    const s = shell();
    expect(s.place('chart', 'replace')).toEqual({ ok: true, changed: true });
    expect(s.maximized.value).toBe('chart');
    expect(s.placements.placementOf('chart')).toBe('replace');
    // back beside at its side: the maximize ends, the pane stays
    s.place('chart', 'beside', 'right');
    expect(s.maximized.value).toBeUndefined();
    expect(s.placements.placed('chart')).toEqual({ placement: 'beside', side: 'right' });
  });

  it('over: the view leaves its place and lies over the content; off removes it; shown again it is back in its place', () => {
    const s = shell();
    s.show('chart');
    expect(s.place('chart', 'over')).toEqual({ ok: true, changed: true });
    expect(s.placements.over.value).toBe('chart');
    expect(s.placements.placementOf('chart')).toBe('over');
    // hidden where it was: the layout keeps its place
    expect(s.layout.value.hidden).toContain('chart');
    expect(s.place('chart', 'off')).toEqual({ ok: true, changed: true });
    expect(s.placements.over.value).toBeUndefined();
    s.place('chart', 'over');
    s.show('chart');
    expect(s.placements.over.value).toBeUndefined();
    expect(groupOf(s, 'chart').id).toBe('right');
  });

  it('a stage view never placed lies over the content, and comes beside from there', () => {
    const s = shell();
    s.place('plot', 'over');
    expect(s.placements.placementOf('plot')).toBe('over');
    expect(findView(s.layout.value, 'plot')).toBeUndefined();
    s.place('plot', 'beside', 'left');
    expect(s.placements.over.value).toBeUndefined();
    expect(s.placements.placed('plot')).toEqual({ placement: 'beside', side: 'left' });
    s.place('plot', 'over');
    s.place('plot', 'replace');
    expect(s.placements.placementOf('plot')).toBe('replace');
  });

  it('at most one over and one replace: a new one ends the one before', () => {
    const s = shell();
    s.place('chart', 'over');
    s.place('plot', 'over');
    expect(s.placements.placementOf('chart')).toBe('off');
    expect(s.placements.placementOf('plot')).toBe('over');
    s.place('chart', 'replace');
    s.place('notes', 'replace');
    expect(s.placements.placementOf('chart')).toBe('off');
    expect(s.placements.placementOf('notes')).toBe('replace');
    expect(s.maximized.value).toBe('notes');
  });

  it('off closes a view beside the content (hidden in its pane); off when off changes nothing', () => {
    const s = shell();
    s.place('chart', 'beside', 'bottom');
    expect(s.place('chart', 'off')).toEqual({ ok: true, changed: true });
    expect(s.placements.placementOf('chart')).toBe('off');
    expect(s.layout.value.hidden).toContain('chart');
    expect(s.place('chart', 'off')).toEqual({ ok: true, changed: false });
    // beside again: back in a pane, shown
    s.place('chart', 'beside', 'right');
    expect(s.placements.placed('chart')).toEqual({ placement: 'beside', side: 'right' });
  });

  it('the person’s placement under the lock and a view’s moves is refused, and changes nothing', () => {
    const s = shell({ locked: true });
    const before = s.layout.value;
    const r = s.place('chart', 'beside', 'left', { by: 'person' });
    expect(r).toEqual({ ok: false, reason: s.labels.layoutLocked });
    expect(s.place('chart', 'over', undefined, { by: 'person' })).toEqual({ ok: false, reason: s.labels.layoutLocked });
    expect(s.layout.value).toBe(before);
    expect(s.placements.over.value).toBeUndefined();
    // the app's own call places it
    expect(s.place('chart', 'beside', 'left').ok).toBe(true);
    const t = new ShellModel({ moves: 'all' });
    t.registerViews([view('fixed', { moves: { region: false } })]);
    expect(t.place('fixed', 'over')).toEqual({ ok: false, reason: t.labels.cannotMove('Fixed') });
    expect(t.place('fixed', 'beside')).toEqual({ ok: false, reason: t.labels.cannotMove('Fixed') });
  });

  it('a placement is one undo step of the person’s; undone, the over view is back in its place', () => {
    const s = shell();
    s.show('chart');
    s.place('chart', 'over', undefined, { by: 'person' });
    expect(s.undoLayout()).toBe(true);
    expect(s.placements.over.value).toBeUndefined();
    expect(s.layout.value.hidden).not.toContain('chart');
  });

  it('the side of a pane is read from the region: the first split on the way to the content where they part', () => {
    const s = shell();
    s.place('chart', 'beside', 'left');
    s.place('notes', 'beside', 'bottom');
    const l = s.layout.value;
    expect(sideOf(l, groupOf(s, 'chart').id)).toBe('left');
    expect(sideOf(l, groupOf(s, 'notes').id)).toBe('bottom');
    expect(mainNode(l).root?.kind).toBe('split');
  });

  it('the motion by what changes: a cut to or from off, a fade into or out of over, a slide between beside and replace', () => {
    expect(motionOf({ placement: 'off' }, { placement: 'beside', side: 'right' })).toBe('cut');
    expect(motionOf({ placement: 'over' }, { placement: 'off' })).toBe('cut');
    expect(motionOf({ placement: 'beside', side: 'right' }, { placement: 'over' })).toBe('fade');
    expect(motionOf({ placement: 'beside', side: 'right' }, { placement: 'replace', side: 'right' })).toBe('slide');
    expect(motionOf({ placement: 'beside', side: 'right' }, { placement: 'beside', side: 'left' })).toBe('slide');
    const s = shell();
    s.place('chart', 'beside', 'right');
    expect(s.placements.moved.value).toMatchObject({ ref: 'chart', motion: 'cut' });
    s.place('chart', 'over');
    expect(s.placements.moved.value).toMatchObject({ ref: 'chart', motion: 'fade' });
  });
});

describe('refusals', () => {
  /** Properties refuses beside (too wide); Chart sits only at the right or the bottom; Notes refuses over by a state. */
  function refusing() {
    const busy = new State<string | undefined>(undefined);
    const s = new ShellModel({ moves: 'all' });
    s.setArea(1000, 600);
    s.registerViews([
      view('properties', { placements: { refuse: { beside: 'Properties is too wide to sit beside the content' } } }),
      view('chart', { placements: { sides: ['bottom', 'right'] } }),
      view('notes', { placements: { refuse: { over: busy } } }),
    ]);
    return { s, busy };
  }

  it('place returns the view’s reason and changes nothing', () => {
    const { s } = refusing();
    const before = s.layout.value;
    expect(s.place('properties', 'beside', 'right')).toEqual({
      ok: false,
      reason: 'Properties is too wide to sit beside the content',
    });
    expect(s.layout.value).toBe(before);
    // its other placements are taken
    expect(s.place('properties', 'over')).toEqual({ ok: true, changed: true });
  });

  it('a side the view does not take is refused; its first side is the default', () => {
    const { s } = refusing();
    expect(s.place('chart', 'beside', 'left')).toEqual({ ok: false, reason: s.labels.notAtSide('Chart', 'left') });
    expect(s.place('chart', 'beside').ok).toBe(true);
    expect(s.placements.placed('chart')).toEqual({ placement: 'beside', side: 'bottom' });
  });

  it('a reason that is a state is read when asked: it comes and goes', () => {
    const { s, busy } = refusing();
    expect(s.placements.refusal('notes', 'over')).toBeUndefined();
    busy.set('Notes is saving');
    expect(s.place('notes', 'over')).toEqual({ ok: false, reason: 'Notes is saving' });
    busy.set(undefined);
    expect(s.place('notes', 'over').ok).toBe(true);
  });

  it('the rows (a menu’s): the placement checked, a refused one greyed with its reason, flipping with its state', () => {
    const { s, busy } = refusing();
    s.place('chart', 'beside', 'right');
    const rows = placementRows(s, 'chart');
    expect(rows.find((r) => r.id === 'place:beside-right')!.checked).toBe(true);
    expect(rows.find((r) => r.id === 'place:beside-left')!.disabled).toBe(s.labels.notAtSide('Chart', 'left'));
    const over = () => placementRows(s, 'notes').find((r) => r.id === 'place:over')!;
    expect(over().disabled).toBeUndefined();
    busy.set('Notes is saving');
    expect(over().disabled).toBe('Notes is saving');
    over().run();
    expect(s.placements.placementOf('notes')).toBe('off');
  });

  it('view.place: a row a placement and side for each view, a refused one saying why; its run blocked by it', async () => {
    const { s, busy } = refusing();
    const place = shellCommands(s).find((c) => c.id === 'view.place')!;
    const rows = place.presets!(undefined);
    const props = rows.filter((r) => r.values.ref === 'properties');
    expect(props.map((r) => r.title)).toEqual([
      'Properties: Replace the content',
      'Properties: Beside the content, right',
      'Properties: Beside the content, left',
      'Properties: Beside the content, bottom',
      'Properties: Beside the content, top',
      'Properties: Over the content',
      'Properties: Off',
    ]);
    expect(props[1].description).toBe('Properties is too wide to sit beside the content');
    expect(props[5].description).toBeUndefined();
    // a reason flipping flips the row
    const notesOver = () => place.presets!(undefined).find((r) => r.id === 'notes:over')!;
    expect(notesOver().description).toBeUndefined();
    busy.set('Notes is saving');
    expect(notesOver().description).toBe('Notes is saving');
    expect(place.check!({ ref: 'notes', placement: 'over' }, undefined)).toBe('Notes is saving');
    busy.set(undefined);
    expect(place.check!({ ref: 'notes', placement: 'over' }, undefined)).toBeUndefined();
    const ran = await place.run({ ref: 'chart', placement: 'beside-right' }, undefined, new AbortController().signal, {
      origin: 'person',
    });
    expect(ran).toMatchObject({ message: 'Chart: Beside the content, right', changed: true });
    expect(s.placements.placed('chart')).toEqual({ placement: 'beside', side: 'right' });
  });
});

describe('review fixes', () => {
  it('a view flagged off while over the content is no longer over', () => {
    const shown = new State(true);
    const s = new ShellModel({ moves: 'all' });
    s.registerViews([view('chart', { home: 'stage', visible: shown })]);
    s.place('chart', 'over');
    shown.set(false);
    expect(s.placements.over.value).toBeUndefined();
    expect(s.placements.placementOf('chart')).toBe('off');
  });

  it('save writes the over view shown in its place (as a maximized view is saved shown); restored, it is there', () => {
    const s = shell();
    s.show('chart');
    s.place('chart', 'over');
    const saved = s.save();
    expect(saved.hidden).not.toContain('chart');
    expect(findView(saved, 'chart')!.group.id).toBe('right');
    const t = shell();
    t.restore(saved);
    expect(t.layout.value.hidden).not.toContain('chart');
    // a view hidden by the person before it went over stays hidden in the saved layout
    s.place('chart', 'off');
    s.place('notes', 'over');
    expect(s.save().hidden).toContain('chart');
  });

  it('a view in a background tab of a pane is not beside; placed beside at its side it is shown in its tab', () => {
    const s = shell();
    s.place('chart', 'beside', 'right');
    const g = groupOf(s, 'chart').id;
    s.move('notes', { kind: 'tab', group: g });
    expect(groupOf(s, 'chart').active).toBe('notes');
    expect(s.placements.placementOf('chart')).toBe('off');
    expect(placementRows(s, 'chart').find((r) => r.id === 'place:beside-right')!.checked).toBe(false);
    expect(placementItem(s, 'chart').pressed!.value).toBe(false);
    expect(s.place('chart', 'beside', 'right')).toEqual({ ok: true, changed: true });
    expect(groupOf(s, 'chart')).toMatchObject({ id: g, active: 'chart' });
    expect(groupOf(s, 'notes').id).toBe(g);
    expect(s.placements.placed('chart')).toEqual({ placement: 'beside', side: 'right' });
    // replace from a background tab: shown in its tab and maximized, nothing moved
    s.show('notes');
    expect(s.place('chart', 'replace').ok).toBe(true);
    expect(groupOf(s, 'chart')).toMatchObject({ id: g, active: 'chart' });
    expect(s.maximized.value).toBe('chart');
  });

  it('a move refused on the way from over changes nothing: the view stays over', () => {
    const s = shell();
    s.place('plot', 'over');
    const move = vi.spyOn(s, 'move').mockReturnValue({ refused: 'nowhere' });
    expect(s.place('plot', 'beside', 'left').ok).toBe(false);
    expect(s.placements.over.value).toBe('plot');
    expect(s.place('plot', 'replace').ok).toBe(false);
    expect(s.placements.over.value).toBe('plot');
    move.mockRestore();
  });

  it('under replace the content’s share is the free rectangle (the replaced view takes it)', () => {
    const s = shell();
    s.place('chart', 'beside', 'right');
    expect(s.contentRect.value).not.toEqual(s.free.value);
    s.place('chart', 'replace');
    expect(s.contentRect.value).toEqual(s.free.value);
    s.place('chart', 'beside', 'right');
    expect(s.contentRect.value).not.toEqual(s.free.value);
  });

  it('a view open as a card placed over leaves its card (its body is drawn once)', () => {
    const s = shell();
    s.registerViews([view('info', { home: 'card' })]);
    s.show('info');
    expect(s.card.value?.ref).toBe('info');
    expect(s.place('info', 'over').ok).toBe(true);
    expect(s.card.value).toBeUndefined();
    expect(s.placements.over.value).toBe('info');
  });

  it('what is kept for a view over the content goes when it leaves the over placement for no place', () => {
    const s = shell();
    s.show('plot', { subject: 'x' });
    s.place('plot', 'over');
    expect(s.subject('plot').value).toBe('x');
    s.place('plot', 'off');
    expect(s.subject('plot').value).toBeUndefined();
  });

  it('a toolbar item’s menu keeps its rows while nothing they show changes (a splitter’s frames)', () => {
    const s = shell();
    s.place('chart', 'beside', 'right');
    const item = placementItem(s, 'chart');
    const menu = item.menu as unknown as { value: unknown };
    const rows = menu.value;
    s.resize(groupOf(s, 'chart').id, 250);
    s.resize(groupOf(s, 'chart').id, 260);
    expect(menu.value).toBe(rows);
    s.place('chart', 'beside', 'left');
    expect(menu.value).not.toBe(rows);
  });
});

describe('the toolbar item’s press (shell §2.1, Toolbar items)', () => {
  const story = () => {
    const s = new ShellModel({ docking: 'over', moves: 'all', sizes: { left: 180 } });
    s.setArea(1440, 900);
    s.registerViews(placementViews);
    return s;
  };

  it('a view refusing beside (the story’s Properties) is laid over by a press, never pressed into nothing', () => {
    const s = story();
    const item = placementItem(s, 'properties');
    item.run!(undefined as never);
    expect(s.placements.placementOf('properties')).toBe('over');
    item.run!(undefined as never);
    expect(s.placements.placementOf('properties')).toBe('off');
    item.run!(undefined as never);
    expect(s.placements.placementOf('properties')).toBe('over');
  });

  it('its last placement refused now, a press takes the first it allows; allowed, the last again', () => {
    const s = shell();
    const reason = new State<string | undefined>(undefined);
    s.registerViews([
      view('table', { home: 'stage', placements: { sides: ['left', 'bottom'], refuse: { beside: reason } } }),
    ]);
    const item = placementItem(s, 'table');
    s.place('table', 'beside', 'bottom');
    item.run!(undefined as never);
    expect(s.placements.placementOf('table')).toBe('off');
    reason.set('Too wide');
    item.run!(undefined as never);
    expect(s.placements.placed('table')).toEqual({ placement: 'over' });
    item.run!(undefined as never);
    reason.set(undefined);
    s.place('table', 'beside', 'bottom');
    s.place('table', 'off');
    item.run!(undefined as never);
    expect(s.placements.placed('table')).toEqual({ placement: 'beside', side: 'bottom' });
  });

  it('a view refusing every placement: the press does nothing and the item says why (greyed)', () => {
    const s = shell();
    const no = 'Needs a document';
    s.registerViews([view('doc', { home: 'stage', placements: { refuse: { beside: no, over: no, replace: no } } })]);
    const item = placementItem(s, 'doc');
    const disabled = item.disabled as unknown as { value: unknown };
    expect(disabled.value).toBe(no);
    const before = s.layout.value;
    item.run!(undefined as never);
    expect(s.placements.placementOf('doc')).toBe('off');
    expect(s.layout.value).toBe(before);
    expect((placementItem(s, 'chart').disabled as unknown as { value: unknown }).value).toBe(false);
  });
});

describe('the toolbar item’s press is never silent', () => {
  const title = (item: ReturnType<typeof placementItem>) => item.face?.value.title ?? item.title;

  it('a placement its move refuses on the way passes to the next; every one refused, the item says why', () => {
    const s = shell();
    s.registerViews([view('table', { home: 'stage' })]);
    const item = placementItem(s, 'table');
    const move = vi.spyOn(s, 'move').mockReturnValue({ refused: 'cannotMove' });
    item.run!(undefined as never);
    expect(s.placements.placementOf('table')).toBe('over');
    item.run!(undefined as never);
    expect(s.placements.placementOf('table')).toBe('off');
    // over refused too: nothing moves, and the item's tip says why
    s.registerViews([view('table', { home: 'stage', placements: { refuse: { over: 'No room' } } })]);
    const item2 = placementItem(s, 'table');
    const before = s.layout.value;
    item2.run!(undefined as never);
    expect(s.layout.value).toBe(before);
    expect(title(item2)).toContain(s.labels.cannotMove('Table'));
    move.mockRestore();
  });

  it('a placed view the person may not remove: the press does nothing and the item says why, its menu still open', () => {
    const s = shell();
    s.registerViews([view('fixed', { home: 'stage', removable: false })]);
    s.place('fixed', 'beside', 'right');
    const item = placementItem(s, 'fixed');
    item.run!(undefined as never);
    expect(s.placements.placementOf('fixed')).toBe('beside');
    expect(title(item)).toContain(s.labels.cannotRemove('Fixed'));
    expect((item.disabled as unknown as { value: unknown }).value).toBe(false);
    // the next change of what it shows: the tip is its own again
    s.place('fixed', 'over');
    expect(title(item)).not.toContain(s.labels.cannotRemove('Fixed'));
  });

  it('the item’s greyed state follows its refusal as a state changes', () => {
    const s = shell();
    const no = new State<string | undefined>(undefined);
    s.registerViews([view('doc', { home: 'stage', placements: { refuse: { beside: no, over: no, replace: no } } })]);
    const disabled = placementItem(s, 'doc').disabled as unknown as { value: unknown };
    expect(disabled.value).toBe(false);
    no.set('Needs a document');
    expect(disabled.value).toBe('Needs a document');
    no.set(undefined);
    expect(disabled.value).toBe(false);
  });
});
