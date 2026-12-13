/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Linked panes and the stage's toolbar items (shell §2.1), headless: `PaneLinks`' sets, the pane menu's Link and Unlink,
// `placementItem` (a toggle with the placements as a choice) and `paneToggle` (pressed while its view shows).

import { describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { linksOf, PaneLinks } from '../pane-map.js';
import { paneToggle, placementItem } from '../placement-items.js';
import { ShellModel, type ShellViewDef } from '../shell-model.js';
import { paneMenu } from '../view-menu.js';
import { submenuRows } from '../../components/context-menu/context-menu.js';

const view = (id: string, extra: Partial<ShellViewDef> = {}): ShellViewDef => ({
  id,
  title: id[0].toUpperCase() + id.slice(1),
  icon: 'box',
  render: { mount: () => () => {} },
  ...extra,
});

/** A toolbar button's anchor (the items ignore it). */
const anchor = {} as HTMLElement;

function shell() {
  const s = new ShellModel({ moves: 'all' });
  s.setArea(1000, 600);
  s.registerViews([view('left', { home: 'stage' }), view('right', { home: 'stage' }), view('notes')]);
  return s;
}

describe('PaneLinks', () => {
  it('links panes into sets, one set a pane; unlink takes one out; a set of one goes', () => {
    const links = new PaneLinks();
    links.link('content', 'a');
    links.link('b', 'a');
    expect([...links.sets.value[0]].sort()).toEqual(['a', 'b', 'content']);
    expect([...links.linked('a')].sort()).toEqual(['b', 'content']);
    links.link('c', 'd');
    expect(links.sets.value).toHaveLength(2);
    links.link('c', 'a');
    expect(links.sets.value).toHaveLength(1);
    links.unlink('a');
    expect(links.linked('a')).toEqual([]);
    links.unlink('b');
    links.unlink('c');
    links.unlink('d');
    expect(links.sets.value).toEqual([]);
  });

  it('made with a shell: its pane menu offers Link › each other pane, and Unlink while linked', () => {
    const s = shell();
    const links = new PaneLinks(s);
    expect(linksOf(s)).toBe(links);
    s.place('left', 'beside', 'left');
    s.place('right', 'beside', 'right');
    const menu = () => paneMenu(s, 'left');
    const link = menu().find((i) => i.id === 'link')!;
    expect(submenuRows(link).map((i) => i.label)).toEqual(['Link with Main', 'Link with Right']);
    expect(menu().find((i) => i.id === 'unlink')).toBeUndefined();
    submenuRows(link)
      .find((i) => i.label === 'Link with Right')!
      .run();
    expect(links.linked('left')).toEqual(['right']);
    expect(submenuRows(menu().find((i) => i.id === 'link')!).map((i) => i.label)).toEqual(['Link with Main']);
    menu()
      .find((i) => i.id === 'unlink')!
      .run();
    expect(links.linked('left')).toEqual([]);
    // without links made for the shell: no rows
    const t = shell();
    t.place('left', 'beside', 'left');
    expect(paneMenu(t, 'left').find((i) => i.id === 'link' || i.id === 'unlink')).toBeUndefined();
  });
});

describe('PaneLinks: a pane closed', () => {
  it('leaves its links: hidden in its place, or out of the layout', () => {
    const s = shell();
    const links = new PaneLinks(s);
    s.place('left', 'beside', 'left');
    s.place('right', 'beside', 'right');
    s.show('notes');
    links.link('left', 'right');
    links.link('left', 'content');
    s.close('right');
    expect(links.linked('left')).toEqual(['content']);
    s.place('left', 'off');
    expect(links.sets.value).toEqual([]);
    // a view never placed is no pane: linking it is kept until it leaves (here: it is in the right column)
    links.link('notes', 'content');
    expect(links.linked('notes')).toEqual(['content']);
  });
});

describe('placementItem', () => {
  it('a press toggles the view: off to its last placement, else off; pressed while placed', () => {
    const s = shell();
    const item = placementItem(s, 'left');
    expect(item.title).toBe('Place Left');
    expect(item.pressed!.value).toBe(false);
    item.run!(anchor);
    // never placed: beside at its first side
    expect(s.placements.placed('left')).toEqual({ placement: 'beside', side: 'right' });
    expect(item.pressed!.value).toBe(true);
    s.place('left', 'over');
    item.run!(anchor);
    expect(s.placements.placementOf('left')).toBe('off');
    expect(item.pressed!.value).toBe(false);
    item.run!(anchor);
    expect(s.placements.placementOf('left')).toBe('over');
  });

  it('its menu: the placements as a choice, the one it has pressed, a refused one greyed, a reason flipping a row', () => {
    const reason = new State<string | undefined>(undefined);
    const s = new ShellModel({ moves: 'all' });
    s.registerViews([view('chart', { home: 'stage', placements: { sides: ['right'], refuse: { over: reason } } })]);
    const item = placementItem(s, 'chart');
    const menu = item.menu as unknown as State<readonly { id: string; disabled?: string | boolean; run?(): void }[]>;
    const row = (id: string) => menu.value.find((r) => r.id === id)!;
    expect(menu.value.map((r) => r.id)).toEqual([
      'place:replace',
      'place:beside-right',
      'place:beside-left',
      'place:beside-bottom',
      'place:beside-top',
      'place:over',
      'place:off',
    ]);
    expect(row('place:beside-left').disabled).toBe(s.labels.notAtSide('Chart', 'left'));
    expect(row('place:over').disabled).toBeUndefined();
    reason.set('Chart is loading');
    expect(row('place:over').disabled).toBe('Chart is loading');
    row('place:beside-right').run!();
    const pressed = (id: string) =>
      (menu.value.find((r) => r.id === id) as { pressed?: State<boolean> }).pressed!.value;
    expect(pressed('place:beside-right')).toBe(true);
    expect(pressed('place:off')).toBe(false);
  });
});

describe('paneToggle', () => {
  it('pressed while its view shows; a press hides it where it is, or shows it back there', () => {
    const s = shell();
    s.show('notes');
    const item = paneToggle(s, 'notes');
    expect(item.pressed!.value).toBe(true);
    item.run!(anchor);
    expect(s.layout.value.hidden).toContain('notes');
    expect(item.pressed!.value).toBe(false);
    item.run!(anchor);
    expect(item.pressed!.value).toBe(true);
    // a view over the content shows: a press places it off
    const over = paneToggle(s, 'left');
    s.place('left', 'over');
    expect(over.pressed!.value).toBe(true);
    over.run!(anchor);
    expect(s.placements.placementOf('left')).toBe('off');
  });
});
