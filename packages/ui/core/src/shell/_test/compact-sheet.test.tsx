/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The compact sheet (shell §3.7): a `show` picks its view, also one that changes no layout; a folded group's view
// (the app's rest) leaves the sheet, and is back when the group wakes.

import { afterEach, describe, expect, it, onTestFinished, vi } from 'vitest';
import { classes as cut } from '../../components/cut-text/_generated/cut-text.module.css.js';
import { flush } from '../../dom/index.js';
import { adoptStyles, releaseStyles } from '../../styles/registry.js';
import { classes } from '../_generated/compact.module.css.js';
import { findView } from '../layout.js';
import { type Mounted, mountShell, probeView } from './fixture.js';

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

const views = () => [
  probeView('home', { place: 'head', order: 0, compactBar: true }),
  probeView('layers', { order: 1, compactBar: true }),
];
/** What the sheet shows: its open view's ref, or none. */
const inSheet = () => {
  const sheet = m!.q<HTMLElement>(`.${classes.sheet}`)!;
  if (sheet.dataset.open !== 'true') return undefined;
  return sheet.querySelector<HTMLElement>('[data-msui-view]')?.getAttribute('data-msui-view') ?? undefined;
};
const barButton = (title: string) =>
  [...m!.root.querySelectorAll<HTMLElement>(`.${classes.button}`)].find((b) => b.textContent === title)!;

describe('the compact sheet (shell §3.7)', () => {
  it('a bar’s button carries its view’s ref', () => {
    m = mountShell(views(), { mode: 'compact' });
    flush();
    expect(barButton('Layers').dataset.ref).toBe('layers');
  });

  it('a show picks a view already active in an open group', () => {
    m = mountShell(views(), { mode: 'compact' });
    m.shell.show('layers');
    flush();
    expect(inSheet()).toBe('layers');
    // its bar button again: the sheet closes, the layout as it was
    barButton('Layers').click();
    flush();
    expect(inSheet()).toBeUndefined();
    // already active in its open group: the show changes no open view
    const place = findView(m.shell.layout.value, 'layers')!;
    expect(place.group.active).toBe('layers');
    expect(place.group.fold).toBeUndefined();
    m.shell.show('layers');
    flush();
    expect(inSheet()).toBe('layers');
  });

  it('a rested group’s view leaves the sheet, back when it wakes', () => {
    m = mountShell(views(), { mode: 'compact' });
    m.shell.show('layers');
    flush();
    expect(inSheet()).toBe('layers');
    const group = findView(m.shell.layout.value, 'layers')!.group.id;
    m.shell.rest(group);
    flush();
    expect(inSheet()).toBeUndefined();
    m.shell.wake(group);
    flush();
    expect(inSheet()).toBe('layers');
  });

  it('the first tap on a rested group’s tab shows its view again', () => {
    m = mountShell(views(), { mode: 'compact' });
    m.shell.show('layers');
    flush();
    m.shell.rest(findView(m.shell.layout.value, 'layers')!.group.id);
    flush();
    expect(inSheet()).toBeUndefined();
    barButton('Layers').click();
    flush();
    expect(inSheet()).toBe('layers');
    barButton('Layers').click();
    flush();
    expect(inSheet()).toBeUndefined();
  });

  it('a show of a pane’s view leaves the sheet as it is', () => {
    m = mountShell([...views(), probeView('chart', { home: 'stage' })], { mode: 'compact', moves: 'all' });
    m.shell.show('layers');
    flush();
    m.shell.place('chart', 'beside', 'right');
    m.shell.show('chart');
    flush();
    expect(inSheet()).toBe('layers');
  });

  it('a bar button is as wide as its label asks, and a label out of room is cut, never over the next one', () => {
    adoptStyles(document);
    onTestFinished(() => releaseStyles(document));
    m = mountShell([...views(), probeView('about', { order: 2 })], { mode: 'compact' });
    const bar = [...m.root.querySelectorAll<HTMLElement>(`.${classes.button}`)];
    expect(bar.map((b) => b.textContent)).toEqual(['Home', 'Layers', 'More']);
    for (const b of bar) {
      const label = b.lastElementChild as HTMLElement;
      expect(label.classList.contains(cut.cut)).toBe(true);
      expect(getComputedStyle(b).flex).toBe('1 1 auto');
      // (its label's width, never a floor that cuts a longer one beside it)
      expect(getComputedStyle(b).minWidth).toBe('0px');
      expect(getComputedStyle(label).maxWidth).toBe('100%');
      expect(getComputedStyle(label).overflow).toBe('hidden');
    }
  });

  it('its bar holds as many buttons as have a touch target’s width each, in their order; the rest are under More', () => {
    const many = Array.from({ length: 12 }, (_, i) => probeView(`view${i}`, { order: i, compactBar: true }));
    m = mountShell(many, { mode: 'compact' });
    const names = () => [...m!.root.querySelectorAll<HTMLElement>(`.${classes.button}`)].map((b) => b.textContent);
    m.shell.setWidth(390);
    flush();
    // 382 px between its sides: 8 of 44, the last More
    expect(names()).toEqual(['View0', 'View1', 'View2', 'View3', 'View4', 'View5', 'View6', 'More']);
    barButton('More').click();
    flush();
    const rows = [...document.querySelectorAll('[role="menuitem"]')].map((r) => r.textContent?.trim());
    expect(rows).toEqual(['View7', 'View8', 'View9', 'View10', 'View11']);
    // all of them with room, without a More
    m.shell.setWidth(600);
    flush();
    expect(names().length).toBe(12);
    expect(names()).not.toContain('More');
  });
});

describe('the compact bar’s More (shell §3.7)', () => {
  it('holds the rail’s items after the views: a press, a menu of its own a submenu; there with items alone', async () => {
    m = mountShell(views(), { mode: 'compact' });
    flush();
    const more = () => m!.root.querySelector<HTMLElement>(`.${classes.button}[aria-haspopup="menu"]`);
    expect(more()).toBeNull();
    const run = vi.fn();
    const dark = vi.fn();
    const off = m.shell.registerRailItems([
      { id: 'share', icon: 'share-2', label: 'Share', run },
      { id: 'theme', icon: 'moon', label: 'Theme', menu: () => [{ id: 'dark', label: 'Dark', run: dark }] },
    ]);
    flush();
    more()!.click();
    flush();
    const item = (name: string) =>
      [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((e) => e.textContent!.startsWith(name))!;
    item('Share').click();
    flush();
    expect(run).toHaveBeenCalledTimes(1);
    more()!.click();
    flush();
    item('Theme').click();
    flush();
    item('Dark').click();
    flush();
    expect(dark).toHaveBeenCalledTimes(1);
    off();
    flush();
    expect(more()).toBeNull();
  });
});
