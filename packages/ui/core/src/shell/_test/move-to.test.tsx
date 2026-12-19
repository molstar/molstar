// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { type ContextMenuItem, submenuRows } from '../../components/context-menu/context-menu.js';
import { flush } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { dockLoader } from '../dock-load.js';
import { findView, inRegion, railGroup } from '../layout.js';
import { shellCommands } from '../shell-commands.js';
import { paneMenu, railMenu, viewMenu } from '../view-menu.js';
import { mountDocked } from './dock-geometry.js';
import type { Mounted } from './fixture.js';

// Move to (docking L5, shell §4): every place a drag offers, in words, over `dock-geometry.ts`'s geometry (Files and
// Properties in the left group; Notes and Outline in the rail's group).

// The drag's chunk loads on first use (`dock-load.ts`): these tests drive it from the first press, as a person who has
// already pressed a tab does (the first press's own wait is the "loads on first use" block's).
beforeAll(() => dockLoader.load());

let mounted: Mounted | undefined;
afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  mounted?.dispose();
  mounted = undefined;
  // what a test said is not the next one's (the announcer's region is the document's)
  flushAnnouncements();
  announcerRegion()?.remove();
});
const mount = (...args: Parameters<typeof mountDocked>) => (mounted = mountDocked(...args));

const moveTo = (m: Mounted, ref: string) => viewMenu(m.shell, ref).find((i) => i.id === 'move-to');
/** A menu's rows as `label` (a submenu's rows indented under it), with a greyed row's reason. */
const words = (items: readonly ContextMenuItem[], depth = 0): string[] =>
  items.flatMap((i) => [
    `${'  '.repeat(depth)}${i.label}${i.disabled ? ` [${i.disabled}]` : ''}`,
    ...words(submenuRows(i), depth + 1),
  ]);
const find = (items: readonly ContextMenuItem[] | undefined, label: string): ContextMenuItem =>
  (items ?? []).flatMap((i) => [i, ...submenuRows(i)]).find((i) => i.label === label)!;
const overlay = (m: Mounted) => m.q('[data-msui-dock]')!;
/** What the announcer said last (dom §7): its last message of the frame. */
const status = (_m: Mounted) => {
  flushAnnouncements();
  return announcerRegion()?.lastElementChild?.textContent ?? '';
};
/** Escape (an open flyout takes it first and closes alone). */
const escape = () => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
  flush();
};
const groupOf = (m: Mounted, ref: string) => findView(m.shell.layout.value, ref)!.group;

describe('Move to: the rows', () => {
  it('lists every place a drag offers, named as the drag names them; one that changes nothing is not listed', () => {
    const m = mount();
    expect(words(submenuRows(moveTo(m, 'files')!))).toEqual([
      'New group in the left column',
      'New group in the right column',
      'New group at the bottom',
      'Into the rail, at the end',
      'Out of its group',
      '  Above Files',
      '  Below Files',
      'Beside Notes',
      '  Above Notes',
      '  Below Notes',
      'Beside the content',
      '  Split left of the content',
      '  Split right of the content',
      '  Above the content',
      '  Below the content',
      'Band at the left [Files does not lie at the left]',
      'Band at the right [Files does not lie at the right]',
      'Band at the top',
      'Band at the bottom',
      'Replace the content',
      'Over the content',
      'Window',
    ]);
    // a rail button's view: the left group is a join, its own group "Out of its group"
    expect(words(submenuRows(railMenu(m.shell, 'outline').find((i) => i.id === 'move-to')!)).slice(3, 8)).toEqual([
      'Join Files',
      'Beside Files',
      '  Above Files',
      '  Below Files',
      'Out of its group',
    ]);
  });

  it('holds the placements on the stage: Beside the content › a place (its share), Replace and Over; a refusal greyed', () => {
    const m = mount(
      { moves: 'all' },
      { files: { placements: { sides: ['right'], refuse: { over: 'Files is busy' } } } },
    );
    const files = submenuRows(moveTo(m, 'files')!);
    expect(find(files, 'Over the content').disabled).toBe('Files is busy');
    expect(find(files, 'Split left of the content').disabled).toBe(m.shell.labels.notAtSide('Files', 'left'));
    find(files, 'Split right of the content').run();
    flush();
    expect(m.shell.placements.placed('files')).toEqual({ placement: 'beside', side: 'right' });
    expect(groupOf(m, 'files').size).toBe(Math.round(0.4 * m.shell.free.value.width));
    // its own placement is no place to move to
    find(submenuRows(moveTo(m, 'files')!), 'Replace the content').run();
    flush();
    expect(m.shell.placements.placementOf('files')).toBe('replace');
    expect(find(submenuRows(moveTo(m, 'files')!), 'Replace the content')).toBeUndefined();
    // the separate stage rows are gone from the view's menu
    expect(viewMenu(m.shell, 'notes').map((i) => i.id)).not.toEqual(
      expect.arrayContaining([expect.stringMatching(/^stage-(right|below|above)$/)]),
    );
  });

  it('is in ⋯, a tab’s menu, a rail button’s, a pane’s; at the menu of every frame', () => {
    const m = mount();
    expect(viewMenu(m.shell, 'properties').map((i) => i.id)).toContain('move-to');
    expect(railMenu(m.shell, 'notes').map((i) => i.id)).toContain('move-to');
    expect(railMenu(m.shell, undefined).map((i) => i.id)).not.toContain('move-to');
    m.shell.move('files', { kind: 'region', side: 'right' });
    flush();
    expect(inRegion(m.shell.layout.value, groupOf(m, 'files').id)).toBe(true);
    expect(paneMenu(m.shell, 'files').map((i) => i.id)).toContain('move-to');
  });

  it('a place a lock forbids is greyed with its reason', () => {
    const m = mount(
      { moves: 'all' },
      { files: { moves: { float: false, region: false } }, outline: { moves: { join: false } } },
    );
    const files = submenuRows(moveTo(m, 'files')!);
    expect(find(files, 'Window').disabled).toBe(m.shell.labels.cannotMove('Files'));
    expect(find(files, 'Above the content').disabled).toBe(m.shell.labels.cannotMove('Files'));
    expect(find(files, 'Above Notes').disabled).toBeUndefined();
    // a view that stands alone: no join, with the reason; its own join is not a place
    const outline = submenuRows(moveTo(m, 'outline')!);
    expect(find(outline, 'Join Files').disabled).toBe(m.shell.labels.standsAlone('Outline'));
  });

  it('a fixed view, and a locked layout, have no Move to', () => {
    const m = mount({ moves: 'chosen' }, { files: { moves: true } });
    expect(moveTo(m, 'files')).toBeDefined();
    expect(moveTo(m, 'properties')).toBeUndefined();
    expect(railMenu(m.shell, 'notes').map((i) => i.id)).not.toContain('move-to');
    m.shell.locked.set(true);
    expect(moveTo(m, 'files')).toBeUndefined();
  });
});

describe('Move to: the preview and the move', () => {
  it('a row active shows the drag’s preview and label; the next row, or the end, takes it away; nothing moves', () => {
    const m = mount();
    const before = m.shell.layout.value;
    const row = find(submenuRows(moveTo(m, 'files')!), 'Below Notes');
    const end = row.onActive!() as () => void;
    flush();
    const o = overlay(m);
    expect(o.hidden).toBe(false);
    expect(o.getAttribute('data-zone')).toBe('split');
    expect(o.querySelector('[class*="pill"]')?.textContent).toBe('Below Notes');
    expect(o.querySelector<HTMLElement>('[class*="preview"]')!.hidden).toBe(false);
    // no guides, no outlines, no ghost: the preview and its label only
    expect(o.querySelectorAll('[data-pictogram]').length).toBe(0);
    expect(o.querySelectorAll('[class*="outline"]').length).toBe(0);
    expect(m.shell.layout.value).toBe(before);
    end();
    expect(o.hidden).toBe(true);
  });

  it('a click moves it as the person: said, one undo step', () => {
    const m = mount();
    const row = find(submenuRows(moveTo(m, 'files')!), 'Below Notes');
    row.run();
    flush();
    expect(railGroup(m.shell.layout.value)?.views).toEqual(['notes', 'outline']);
    expect(groupOf(m, 'files').id).not.toBe(railGroup(m.shell.layout.value)!.id);
    expect(groupOf(m, 'files').views).toEqual(['files']);
    expect(status(m)).toBe('Moved Files: Below Notes');
    expect(m.shell.canUndoLayout.value).toBe(true);
    m.shell.undoLayout();
    expect(groupOf(m, 'files').views).toEqual(['files', 'properties']);
    expect(m.shell.canUndoLayout.value).toBe(false);
  });

  it('Window and the rail row move too', () => {
    const m = mount();
    find(submenuRows(moveTo(m, 'files')!), 'Window').run();
    expect(findView(m.shell.layout.value, 'files')!.window).toBeDefined();
    m.shell.undoLayout();
    find(submenuRows(moveTo(m, 'properties')!), 'Into the rail, at the end').run();
    expect(railGroup(m.shell.layout.value)?.views).toEqual(['notes', 'outline', 'properties']);
    expect(status(m)).toBe('Moved Properties: Into the rail, at the end');
  });

  it('a band edge’s row lays the band there, said, one undo step; at that edge already it is not listed', () => {
    const m = mount();
    find(submenuRows(moveTo(m, 'files')!), 'Band at the bottom').run();
    flush();
    expect(m.shell.bands.of('files')?.edge).toBe('bottom');
    expect(status(m)).toBe('Moved Files: Band at the bottom');
    expect(words(submenuRows(moveTo(m, 'files')!))).not.toContain('Band at the bottom');
    expect(words(submenuRows(moveTo(m, 'files')!))).toContain('Band at the top');
    m.shell.undoLayout();
    expect(m.shell.bands.of('files')).toBeUndefined();
  });

  it('through a real menu: the pointer on a row previews it, Escape closes with nothing moved and no preview left', () => {
    const m = mount();
    const tab = m.qa('[role="tab"]').find((t) => t.textContent?.includes('Files'))!;
    const before = m.shell.layout.value;
    tab.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 }));
    flush();
    const rows = () => [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')];
    const row = (label: string) => rows().find((r) => r.textContent?.includes(label))!;
    row('Move to').click();
    row('Beside Notes').click();
    flush();
    row('Below Notes').focus();
    expect(overlay(m).hidden).toBe(false);
    expect(overlay(m).querySelector('[class*="pill"]')?.textContent).toBe('Below Notes');
    row('Window').focus();
    expect(overlay(m).querySelector('[class*="pill"]')?.textContent).toBe('Window');
    // an open submenu has the first Escape (it closes alone, the focus back on its row: no preview), the menu the next
    escape();
    expect(document.querySelectorAll('[role="menu"]').length).toBe(1);
    expect(overlay(m).hidden).toBe(true);
    escape();
    expect(document.querySelector('[role="menu"]')).toBeNull();
    expect(overlay(m).hidden).toBe(true);
    expect(m.shell.layout.value).toBe(before);
    // Enter on a row (a key's click) moves it
    tab.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 }));
    flush();
    row('Move to').click();
    row('Beside Notes').click();
    flush();
    row('Above Notes').focus();
    row('Above Notes').click();
    flush();
    expect(overlay(m).hidden).toBe(true);
    expect(status(m)).toBe('Moved Files: Above Notes');
    m.shell.undoLayout();
    expect(m.shell.layout.value).toBe(before);
  });
});

describe('Move to: the pointer alone', () => {
  it('a submenu closed by Escape takes its row’s preview away; the main menu stays open', () => {
    const m = mount();
    m.qa('[role="tab"]')
      .find((t) => t.textContent?.includes('Files'))!
      .dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 16 }));
    flush();
    const row = (label: string) =>
      [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((r) => r.textContent?.includes(label))!;
    row('Move to').click();
    row('Beside Notes').click();
    flush();
    // the pointer only: no focus moves
    row('Below Notes').dispatchEvent(new PointerEvent('pointerover', { bubbles: true }));
    expect(overlay(m).hidden).toBe(false);
    escape();
    expect(overlay(m).hidden).toBe(true);
    expect(document.querySelectorAll('[role="menu"]').length).toBe(1);
  });
});

describe('view.move', () => {
  const signal = new AbortController().signal;
  const person = { origin: 'person' };

  it('moves a view to a place by its words, as the person; says why not', () => {
    const m = mount();
    const move = shellCommands(m.shell).find((c) => c.id === 'view.move')!;
    expect(move.presets!(undefined).map((p) => p.title)).toContain('Below Notes');
    expect(move.run({ ref: 'files', to: 'Below Notes' }, undefined, signal, person)).toMatchObject({
      message: 'Moved Files: Below Notes',
      undoable: true,
      changed: true,
    });
    expect(m.shell.canUndoLayout.value).toBe(true);
    expect(move.run({ ref: 'files', to: 'Nowhere' }, undefined, signal, person)).toEqual({
      message: m.shell.labels.noSuchPlace,
      changed: false,
    });
    m.shell.locked.set(true);
    expect(move.when!(undefined)).toBe(m.shell.labels.layoutLocked);
    expect(move.run({ ref: 'files', to: 'Window' }, undefined, signal, person)).toEqual({
      message: m.shell.labels.layoutLocked,
      changed: false,
    });
  });
});

describe('Move to: folded groups, repeated titles, the app’s rules', () => {
  const signal = new AbortController().signal;
  const person = { origin: 'person' };
  const move = (m: Mounted) => shellCommands(m.shell).find((c) => c.id === 'view.move')!;

  it('a folded column’s groups are listed (no preview: no box); the move unfolds it', () => {
    const m = mount();
    m.shell.fold('left');
    flush();
    const rows = words(submenuRows(moveTo(m, 'outline')!));
    expect(rows).toContain('Join Files');
    expect(rows).toContain('Beside Files');
    expect(rows).toContain('  Below Files');
    const join = find(submenuRows(moveTo(m, 'outline')!), 'Join Files');
    expect(join.onActive).toBeUndefined();
    join.run();
    flush();
    expect(groupOf(m, 'outline').views).toEqual(['files', 'properties', 'outline']);
    expect(groupOf(m, 'outline').fold).toBeUndefined();
  });

  it('two groups whose open views share a title: ids from the target, labels made unique, each place reachable', () => {
    const m = mount({ moves: 'all' }, { outline: { title: 'Notes' } });
    m.shell.move('outline', { kind: 'split', node: groupOf(m, 'notes').id, side: 'bottom' });
    flush();
    const c = move(m);
    const presets = c.presets!(undefined);
    expect(new Set(presets.map((p) => p.id)).size).toBe(presets.length);
    expect(new Set(presets.map((p) => p.title)).size).toBe(presets.length);
    const titles = presets.map((p) => p.title);
    expect(titles).toContain('Above Notes');
    expect(titles).toContain('Above Notes (2)');
    const second = presets.find((p) => p.title === 'Above Notes (2)')!;
    expect(c.run({ ref: 'files', to: second.values.to }, undefined, signal, person)).toMatchObject({ changed: true });
    m.shell.undoLayout();
    expect(c.run({ ref: 'files', to: second.id }, undefined, signal, person)).toMatchObject({ changed: true });
    expect(groupOf(m, 'files').views).toEqual(['files']);
  });

  it('the app’s run is under the app’s rules: a view the person may not move, only its `moves` object', () => {
    const m = mount({ moves: 'chosen' }, {});
    const c = move(m);
    expect(c.run({ ref: 'files', to: 'Window' }, undefined, signal, person)).toEqual({
      message: m.shell.labels.noSuchPlace,
      changed: false,
    });
    expect(c.run({ ref: 'files', to: 'Window' }, undefined, signal)).toMatchObject({ changed: true });
    expect(findView(m.shell.layout.value, 'files')!.window).toBeDefined();
  });

  it('says its result once: the command returns the message, the frame does not also announce it', () => {
    const m = mount();
    const r = move(m).run({ ref: 'files', to: 'Below Notes' }, undefined, signal, person);
    expect(r).toMatchObject({ message: 'Moved Files: Below Notes' });
    expect(status(m) ?? '').toBe('');
  });
});

describe('Move to: the drag’s chunk still loading', () => {
  const settle = async () => {
    for (let i = 0; i < 5; i++) await Promise.resolve();
    await new Promise((r) => setTimeout(r, 0));
  };
  // forgotten for these, loaded again after (the other tests of the file find it)
  afterEach(async () => {
    vi.useRealTimers();
    await dockLoader.load();
  });

  it('loads when the browser is idle after the mount (a timer where there is no idle callback)', async () => {
    vi.useFakeTimers();
    dockLoader.reset();
    mount();
    expect(dockLoader.started).toBe(false);
    vi.advanceTimersByTime(199);
    expect(dockLoader.started).toBe(false);
    vi.advanceTimersByTime(2);
    expect(dockLoader.started).toBe(true);
    vi.useRealTimers();
    await settle();
    expect(dockLoader.module).toBeDefined();
  });

  it('a menu built meanwhile has its Move to row, its submenu filled when the places are read', async () => {
    dockLoader.reset();
    const m = mount();
    const row = moveTo(m, 'files')!;
    expect(row).toBeDefined();
    expect(words(submenuRows(row))).toEqual(['… [Move to]']);
    await settle();
    expect(words(submenuRows(row))).toContain('Beside Notes');
  });

  it('the palette’s presets of view.move are listed again when the places arrive', async () => {
    dockLoader.reset();
    const m = mount();
    const move = shellCommands(m.shell).find((c) => c.id === 'view.move')!;
    const before = move.presetsChanged!.value;
    expect(move.presets!(undefined)).toEqual([]);
    await settle();
    expect(move.presetsChanged!.value).not.toBe(before);
    expect(move.presets!(undefined).map((p) => p.title)).toContain('Below Notes');
  });
});
