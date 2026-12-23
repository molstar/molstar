/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { KeyPlatform } from '../../../keys/keys.js';
import { createRoot } from '../../../dom/index.js';
import { DragSlopPx, type MenuItem } from '../context-menu.js';
import { HoldMs, installMenuRoutes, type MenuRoutesOptions, openRouteMenu } from '../menu-routes.js';
import { ContextMenus } from '../routes.js';

interface Thing {
  readonly kind: string;
  readonly id: string;
}

const row = (id: string, run: () => void = () => {}): MenuItem => ({ id, label: id, run });

let dispose: (() => void) | undefined;
afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  dispose?.();
  dispose = undefined;
  vi.useRealTimers();
  document.body.innerHTML = '';
});

/** A list of rows (`data-id`, a kind each) and a legend entry, one listener on their container. */
function setup(options: MenuRoutesOptions = {}, selected: ReadonlySet<string> = new Set()) {
  const root = document.createElement('div');
  root.className = 'msui-root';
  document.body.append(root);
  const list = document.createElement('div');
  root.append(list);
  for (const [id, kind] of [
    ['a.txt', 'file'],
    ['b.txt', 'file'],
    ['docs', 'folder'],
    ['legend:a.txt', 'file'],
  ]) {
    const el = document.createElement('div');
    el.dataset.id = id.replace('legend:', '');
    el.dataset.kind = kind;
    el.tabIndex = -1;
    el.textContent = id;
    list.append(el);
  }
  const menus = new ContextMenus<Thing>({
    kindOf: (t) => t.kind,
    inSelection: (t) => selected.has(t.id),
    selectionKind: 'selection',
  });
  const ran: string[] = [];
  menus.route('file', { rows: (t) => [row(`open ${t.id}`, () => ran.push(`open ${t.id}`)), row('rename')] });
  menus.route('folder', { rows: (t) => [row(`new file in ${t.id}`)] });
  menus.route('selection', { rows: () => [row('archive all')] });
  const find = (from: EventTarget | null) => {
    const el = (from as Element | null)?.closest?.<HTMLElement>('[data-id]');
    return el ? { target: { kind: el.dataset.kind!, id: el.dataset.id! }, anchor: el } : undefined;
  };
  createRoot((d) => {
    dispose = d;
    installMenuRoutes(list, menus, find, options);
  });
  const rowEl = (id: string) => list.querySelector<HTMLElement>(`[data-id="${id}"]`)!;
  return { root, list, menus, ran, rowEl, legend: list.lastElementChild as HTMLElement };
}

const setupMenus = () => {
  const m = new ContextMenus<Thing>({ kindOf: (t) => t.kind });
  m.route('file', { rows: (t) => [row(`open ${t.id}`)] });
  return m;
};
const menus = () => [...document.querySelectorAll<HTMLElement>('[role="menu"]')];
const labels = () =>
  [...(menus()[0]?.querySelectorAll('[role^="menuitem"]:not([data-step])') ?? [])].map((r) => r.textContent);
const right = (el: Element, x = 30, y = 40) =>
  el.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: x, clientY: y }));
const pointer = (el: Element, type: string, init: PointerEventInit) =>
  el.dispatchEvent(new PointerEvent(type, { bubbles: true, cancelable: true, ...init }));
const click = (el: Element) =>
  el.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, detail: 1 }));

describe('installMenuRoutes', () => {
  it('a right-click opens the kind’s menu at the pointer: a row and a legend entry give the same menu', () => {
    const { rowEl, legend } = setup();
    right(rowEl('a.txt'), 30, 40);
    expect(labels()).toEqual(['open a.txt', 'rename']);
    expect(menus()[0].style.transform).toBe('translate(30px, 40px)');
    right(legend, 50, 60);
    expect(menus()).toHaveLength(1);
    expect(labels()).toEqual(['open a.txt', 'rename']);
    right(rowEl('docs'));
    expect(labels()).toEqual(['new file in docs']);
  });

  it('the menu takes the theme of what it opens from: a row in a dark part of a light page, and from the keys', () => {
    const { root, list, rowEl } = setup();
    root.setAttribute('data-msui-theme', 'light');
    list.setAttribute('data-msui-theme', 'dark');
    right(rowEl('a.txt'));
    expect(menus()[0].getAttribute('data-msui-theme')).toBe('dark');
    rowEl('b.txt').dispatchEvent(new KeyboardEvent('keydown', { key: 'ContextMenu', bubbles: true, cancelable: true }));
    expect(menus()).toHaveLength(1);
    expect(menus()[0].getAttribute('data-msui-theme')).toBe('dark');
    // under or over an element: that element's; the root's own theme is not written again (it inherits it)
    const other = document.createElement('button');
    root.append(other);
    openRouteMenu(setupMenus(), { kind: 'file', id: 'a.txt' }, { above: other }, { root });
    expect(menus()[0].hasAttribute('data-msui-theme')).toBe(false);
  });

  it('nothing under the pointer: the browser keeps its own menu', () => {
    const { list } = setup();
    const e = new MouseEvent('contextmenu', { bubbles: true, cancelable: true });
    list.dispatchEvent(e);
    expect(e.defaultPrevented).toBe(false);
    expect(menus()).toHaveLength(0);
  });

  it('a selected thing opens the selection’s menu', () => {
    const { rowEl } = setup({}, new Set(['b.txt']));
    right(rowEl('b.txt'));
    expect(labels()).toEqual(['archive all']);
    right(rowEl('a.txt'));
    expect(labels()).toEqual(['open a.txt', 'rename']);
  });

  it('the menu key and Shift+F10 open it under the anchor; the contextmenu after the key opens no second one', () => {
    const { rowEl } = setup();
    const a = rowEl('a.txt');
    a.getBoundingClientRect = () =>
      ({ left: 12, top: 100, right: 200, bottom: 124, width: 188, height: 24 }) as DOMRect;
    a.focus();
    a.dispatchEvent(new KeyboardEvent('keydown', { key: 'ContextMenu', bubbles: true, cancelable: true }));
    expect(menus()[0].style.transform).toBe('translate(12px, 128px)');
    // the browser's contextmenu after the key goes to the focused menu: nothing more opens
    expect(menus()[0].contains(document.activeElement)).toBe(true);
    right(document.activeElement!, 0, 0);
    expect(menus()).toHaveLength(1);
    expect(menus()[0].style.transform).toBe('translate(12px, 128px)');
    menus()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(menus()).toHaveLength(0);
    // a later contextmenu with no pointer (VoiceOver's VO+Shift+M on the row) opens the row's menu
    right(a, 0, 0);
    expect(labels()).toEqual(['open a.txt', 'rename']);
    menus()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    rowEl('docs').dispatchEvent(
      new KeyboardEvent('keydown', { key: 'F10', shiftKey: true, bubbles: true, cancelable: true }),
    );
    expect(labels()).toEqual(['new file in docs']);
  });

  it('a held press on touch opens it at the press after holdMs; its ending click picks nothing', () => {
    vi.useFakeTimers();
    const { rowEl } = setup();
    const a = rowEl('a.txt');
    const picked = vi.fn();
    a.addEventListener('click', picked);
    pointer(a, 'pointerdown', { pointerType: 'touch', clientX: 20, clientY: 30 });
    vi.advanceTimersByTime(HoldMs - 1);
    expect(menus()).toHaveLength(0);
    vi.advanceTimersByTime(1);
    expect(labels()).toEqual(['open a.txt', 'rename']);
    expect(menus()[0].style.transform).toBe('translate(20px, 30px)');
    // the touch's own long-press menu opens nothing more
    right(a, 20, 30);
    expect(menus()).toHaveLength(1);
    pointer(a, 'pointerup', { pointerType: 'touch', clientX: 20, clientY: 30 });
    click(a);
    expect(picked).not.toHaveBeenCalled();
    // the next click is the person's
    click(a);
    expect(picked).toHaveBeenCalledTimes(1);
  });

  it('a held press that moves past the slop, or ends early, opens nothing', () => {
    vi.useFakeTimers();
    const { rowEl } = setup();
    const a = rowEl('a.txt');
    pointer(a, 'pointerdown', { pointerType: 'touch', clientX: 20, clientY: 30 });
    pointer(a, 'pointermove', { pointerType: 'touch', clientX: 20 + DragSlopPx, clientY: 30 });
    vi.advanceTimersByTime(HoldMs / 2);
    pointer(a, 'pointermove', { pointerType: 'touch', clientX: 21 + DragSlopPx, clientY: 30 });
    vi.advanceTimersByTime(HoldMs);
    expect(menus()).toHaveLength(0);
    pointer(a, 'pointerdown', { pointerType: 'touch', clientX: 20, clientY: 30 });
    pointer(a, 'pointerup', { pointerType: 'touch', clientX: 20, clientY: 30 });
    vi.advanceTimersByTime(HoldMs);
    expect(menus()).toHaveLength(0);
  });

  it('a mouse holds only with `hold`', () => {
    vi.useFakeTimers();
    const off = setup();
    pointer(off.rowEl('a.txt'), 'pointerdown', { pointerType: 'mouse', button: 0 });
    vi.advanceTimersByTime(HoldMs);
    expect(menus()).toHaveLength(0);
    dispose?.();
    document.body.innerHTML = '';
    const on = setup({ hold: true, holdMs: 300 });
    pointer(on.rowEl('a.txt'), 'pointerdown', { pointerType: 'mouse', button: 0 });
    vi.advanceTimersByTime(300);
    expect(labels()).toEqual(['open a.txt', 'rename']);
  });

  it('a right-drag past the slop opens nothing (it panned); a still right-click does', () => {
    const { rowEl } = setup();
    const a = rowEl('a.txt');
    pointer(a, 'pointerdown', { pointerType: 'mouse', button: 2, buttons: 2, clientX: 10, clientY: 10 });
    pointer(a, 'pointermove', { pointerType: 'mouse', buttons: 2, clientX: 10 + DragSlopPx + 1, clientY: 10 });
    pointer(a, 'pointerup', { pointerType: 'mouse', button: 2, clientX: 10 + DragSlopPx + 1, clientY: 10 });
    const e = new MouseEvent('contextmenu', { bubbles: true, cancelable: true });
    a.dispatchEvent(e);
    expect(e.defaultPrevented).toBe(true);
    expect(menus()).toHaveLength(0);
    pointer(a, 'pointerdown', { pointerType: 'mouse', button: 2, buttons: 2, clientX: 10, clientY: 10 });
    pointer(a, 'pointermove', { pointerType: 'mouse', buttons: 2, clientX: 10 + DragSlopPx, clientY: 10 });
    right(a, 10 + DragSlopPx, 10);
    expect(menus()).toHaveLength(1);
  });

  it('its UI removed while it is open, it closes: its keys are the page’s again', async () => {
    const setPath = () => {
      const s = setup();
      const closed = vi.fn();
      const model = new ContextMenus<Thing>({ kindOf: (t) => t.kind });
      const file = { kind: 'file', id: 'a.txt' };
      model.route('file', {
        rows: () => [row('open')],
        steps: () => ({
          steps: [
            { id: 'src', label: 'src', level: 'folder' },
            { id: 'a.txt', label: 'a.txt', level: 'file' },
          ],
          at: 1,
          target: () => file,
        }),
      });
      openRouteMenu(model, file, { x: 0, y: 0 }, { root: s.root, onClose: closed });
      expect(menus()).toHaveLength(1);
      return { ...s, closed };
    };
    const widen = () => {
      const e = new KeyboardEvent('keydown', { key: 'ArrowUp', altKey: true, bubbles: true, cancelable: true });
      document.body.dispatchEvent(e);
      return e.defaultPrevented;
    };
    // the root removed (a viewer closed)
    const gone = setPath();
    gone.root.remove();
    await Promise.resolve();
    expect(gone.closed).toHaveBeenCalledTimes(1);
    expect(widen()).toBe(false);
    dispose?.();
    // the root emptied, itself kept (a host clears its element)
    const emptied = setPath();
    emptied.root.innerHTML = '';
    await Promise.resolve();
    expect(emptied.closed).toHaveBeenCalledTimes(1);
    expect(widen()).toBe(false);
    dispose?.();
    // in a shadow root whose host goes
    const host = document.body.appendChild(document.createElement('div'));
    const inner = host.attachShadow({ mode: 'open' }).appendChild(document.createElement('div'));
    const closed = vi.fn();
    openRouteMenu(setupMenus(), { kind: 'file', id: 'a.txt' }, { x: 0, y: 0 }, { root: inner, onClose: closed });
    host.remove();
    await Promise.resolve();
    expect(closed).toHaveBeenCalledTimes(1);
  });

  it('a menu closing after another opened leaves the other', () => {
    const { root, menus: model, rowEl, ran } = setup();
    const closeA = openRouteMenu(model, { kind: 'file', id: 'a.txt' }, { x: 0, y: 0 }, { root })!;
    const closedB = vi.fn();
    openRouteMenu(model, { kind: 'file', id: 'b.txt' }, { x: 0, y: 0 }, { root, onClose: closedB });
    closeA();
    expect(labels()).toEqual(['open b.txt', 'rename']);
    expect(closedB).not.toHaveBeenCalled();
    // a target with no menu leaves the open one
    expect(openRouteMenu(model, { kind: 'none', id: 'x' }, { x: 0, y: 0 }, { root })).toBeUndefined();
    expect(labels()).toEqual(['open b.txt', 'rename']);
    right(rowEl('a.txt'));
    right(rowEl('b.txt'));
    expect(menus()).toHaveLength(1);
    expect(labels()).toEqual(['open b.txt', 'rename']);
    menus()[0].querySelector<HTMLElement>('[role="menuitem"]')!.click();
    expect(ran).toEqual(['open b.txt']);
    expect(menus()).toHaveLength(0);
  });

  it('uninstalled, it opens nothing', () => {
    const { rowEl } = setup();
    dispose?.();
    dispose = undefined;
    right(rowEl('a.txt'));
    expect(menus()).toHaveLength(0);
  });
});

describe('the title row', () => {
  /** folder › file › line: each thing's path from the root, its menu titled with its path. */
  function steps() {
    const root = document.createElement('div');
    document.body.append(root);
    const parents: Record<string, Thing | undefined> = {
      docs: undefined,
      'a.txt': { kind: 'folder', id: 'docs' },
      'a.txt#1': { kind: 'file', id: 'a.txt' },
    };
    const pathOf = (t: Thing): Thing[] => {
      const up = parents[t.id];
      return up ? [...pathOf(up), t] : [t];
    };
    const byId = new Map<string, Thing>(
      [
        { kind: 'folder', id: 'docs' },
        { kind: 'file', id: 'a.txt' },
        { kind: 'line', id: 'a.txt#1' },
      ].map((t) => [t.id, t]),
    );
    const menus = new ContextMenus<Thing>({ kindOf: (t) => t.kind });
    for (const kind of ['folder', 'file', 'line'])
      menus.route(kind, {
        rows: (t) => [row(`${kind} row 1 (${t.id})`), row(`${kind} row 2`)],
        title: (t) =>
          pathOf(t)
            .map((s) => s.id)
            .join(' › '),
        steps: (t) => {
          const p = pathOf(t);
          return {
            steps: p.map((s) => ({ level: s.kind, id: s.id, label: s.id })),
            at: p.length - 1,
            target: (s) => byId.get(s.id),
            levelLabel: (l) => `the ${l}`,
          };
        },
      });
    menus.route('plain', { rows: () => [row('only')], title: () => 'Plain' });
    return { root, menus };
  }
  const title = () => menus()[0].querySelector('[role="presentation"]')!;
  const step = (which: 'widen' | 'narrow') => menus()[0].querySelector<HTMLElement>(`[data-step="${which}"]`);
  const altKey = (key: string) =>
    document.activeElement!.dispatchEvent(
      new KeyboardEvent('keydown', { key, altKey: true, bubbles: true, cancelable: true }),
    );

  it('says the app’s words; a path adds widen and narrow, named with the level and the key', () => {
    const { root, menus: model } = steps();
    openRouteMenu(model, { kind: 'file', id: 'a.txt' }, { x: 40, y: 50 }, { root });
    expect(title().textContent).toBe('docs › a.txt');
    expect(step('widen')!.getAttribute('aria-label')).toMatch(/^Widen to the folder \((Alt\+↑|⌥↑)\)$/);
    expect(step('narrow')).toBeNull();
    // at the path's end: an empty slot, no button
    expect(title().querySelectorAll('span[aria-hidden="true"]')).toHaveLength(1);
    openRouteMenu(model, { kind: 'plain', id: 'p' }, { x: 0, y: 0 }, { root });
    expect(title().textContent).toBe('Plain');
    expect(step('widen')).toBeNull();
  });

  it('the buttons re-open the menu one step up or down at the same point', () => {
    const { root, menus: model } = steps();
    const closed = vi.fn();
    openRouteMenu(model, { kind: 'line', id: 'a.txt#1' }, { x: 40, y: 50 }, { root, onClose: closed });
    expect(labels()[0]).toBe('line row 1 (a.txt#1)');
    step('widen')!.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(menus()).toHaveLength(1);
    expect(title().textContent).toBe('docs › a.txt');
    expect(labels()).toEqual(['file row 1 (a.txt)', 'file row 2']);
    expect(menus()[0].style.transform).toBe('translate(40px, 50px)');
    step('narrow')!.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(title().textContent).toBe('docs › a.txt › a.txt#1');
    // a step is no close: the caller hears the last menu's
    expect(closed).not.toHaveBeenCalled();
    menus()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(closed).toHaveBeenCalledTimes(1);
  });

  it('Alt+↑ ↓ re-open it, taken in the capture phase before the menu’s arrows, only when it has a path', () => {
    const { root, menus: model } = steps();
    const outer = vi.fn();
    document.addEventListener('keydown', outer, true);
    try {
      openRouteMenu(model, { kind: 'line', id: 'a.txt#1' }, { x: 40, y: 50 }, { root, keyboard: true });
      altKey('ArrowUp');
      expect(title().textContent).toBe('docs › a.txt');
      // from the keyboard: its first row takes the ring
      expect(document.activeElement?.textContent).toBe('file row 1 (a.txt)');
      altKey('ArrowUp');
      expect(title().textContent).toBe('docs');
      // at the end: not taken, nothing re-opens
      altKey('ArrowUp');
      expect(title().textContent).toBe('docs');
      altKey('ArrowDown');
      expect(title().textContent).toBe('docs › a.txt');
      // the menu's own arrows never saw them
      expect(document.activeElement?.textContent).toBe('file row 1 (a.txt)');
      // no path: the key is not taken
      openRouteMenu(model, { kind: 'plain', id: 'p' }, { x: 0, y: 0 }, { root, keyboard: true });
      const seen = vi.fn();
      menus()[0].addEventListener('keydown', seen);
      altKey('ArrowUp');
      expect(seen).toHaveBeenCalledTimes(1);
    } finally {
      document.removeEventListener('keydown', outer, true);
    }
  });

  it('a step to a thing with no menu is greyed and its key not taken', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const model = new ContextMenus<Thing>({ kindOf: (t) => t.kind });
    const steps = [
      { level: 'group', id: 'g', label: 'g' },
      { level: 'file', id: 'a', label: 'a' },
      { level: 'empty', id: 'e', label: 'e' },
    ];
    const things: Thing[] = [
      { kind: 'group', id: 'g' },
      { kind: 'file', id: 'a' },
      { kind: 'empty', id: 'e' },
    ];
    model.route('file', {
      rows: () => [row('open')],
      title: () => 'a',
      steps: () => ({ steps, at: 1, target: (_s, i) => things[i] }),
    });
    model.route('empty', { rows: () => [] });
    openRouteMenu(model, things[1], { x: 0, y: 0 }, { root, keyboard: true });
    // `group` has no route, `empty` no rows
    expect(step('widen')!.getAttribute('aria-disabled')).toBe('true');
    expect(step('narrow')!.getAttribute('aria-disabled')).toBe('true');
    step('widen')!.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(title().textContent).toBe('a');
    for (const key of ['ArrowUp', 'ArrowDown']) {
      const e = new KeyboardEvent('keydown', { key, altKey: true, bubbles: true, cancelable: true });
      const seen = vi.fn();
      menus()[0].addEventListener('keydown', seen, { once: true });
      document.activeElement!.dispatchEvent(e);
      expect(seen).toHaveBeenCalledTimes(1);
      expect(title().textContent).toBe('a');
    }
  });

  it('Home, End and ↓’s wrap stay on the rows; only ↑ from the first row reaches the title’s tools', () => {
    const { root, menus: model } = steps();
    openRouteMenu(model, { kind: 'file', id: 'a.txt' }, { x: 0, y: 0 }, { root, keyboard: true });
    const press = (key: string) =>
      document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key, bubbles: true, cancelable: true }));
    const at = () => document.activeElement?.getAttribute('data-step') ?? document.activeElement?.textContent;
    press('End');
    expect(at()).toBe('file row 2');
    press('ArrowDown');
    expect(at()).toBe('file row 1 (a.txt)');
    press('End');
    press('Home');
    expect(at()).toBe('file row 1 (a.txt)');
    press('ArrowUp');
    expect(at()).toBe('widen');
    press('ArrowDown');
    expect(at()).toBe('file row 1 (a.txt)');
  });

  it('after another menu opened, the first one’s keys are gone', () => {
    const { root, menus: model } = steps();
    openRouteMenu(model, { kind: 'line', id: 'a.txt#1' }, { x: 0, y: 0 }, { root });
    openRouteMenu(model, { kind: 'plain', id: 'p' }, { x: 0, y: 0 }, { root });
    const seen = vi.fn();
    menus()[0].addEventListener('keydown', seen);
    altKey('ArrowUp');
    expect(seen).toHaveBeenCalledTimes(1);
    expect(title().textContent).toBe('Plain');
  });

  it('from the pointer rings no row (the menu holds the focus, ↓ goes to the first row); from the keyboard its first', () => {
    const { root, menus: model } = steps();
    openRouteMenu(model, { kind: 'file', id: 'a.txt' }, { x: 0, y: 0 }, { root });
    expect(document.activeElement).toBe(menus()[0]);
    menus()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true, cancelable: true }));
    expect(document.activeElement?.textContent).toBe('file row 1 (a.txt)');
    // up from the first row: the title's tool, above the rows
    document.activeElement!.dispatchEvent(
      new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }),
    );
    expect(document.activeElement?.getAttribute('data-step')).toBe('widen');
    openRouteMenu(model, { kind: 'file', id: 'a.txt' }, { x: 0, y: 0 }, { root, keyboard: true });
    expect(document.activeElement?.textContent).toBe('file row 1 (a.txt)');
  });
});

describe('a hold and the browser’s own menu', () => {
  it('a contextmenu during a hold (Android’s long press) opens one menu, and the hold none after', () => {
    vi.useFakeTimers();
    const { rowEl } = setup();
    const a = rowEl('a.txt');
    pointer(a, 'pointerdown', { pointerType: 'touch', clientX: 20, clientY: 30 });
    vi.advanceTimersByTime(400);
    right(a, 20, 30);
    expect(menus()).toHaveLength(1);
    const first = menus()[0];
    vi.advanceTimersByTime(HoldMs);
    expect(menus()).toHaveLength(1);
    expect(menus()[0]).toBe(first);
    // its ending click picks nothing
    const picked = vi.fn();
    a.addEventListener('click', picked);
    click(a);
    expect(picked).not.toHaveBeenCalled();
  });

  it('on a Mac with `hold`, a ⌃-press arms no hold: its contextmenu opens the one menu', () => {
    vi.useFakeTimers();
    const mac = KeyPlatform.mac;
    KeyPlatform.mac = true;
    try {
      const { rowEl } = setup({ hold: true });
      const a = rowEl('a.txt');
      pointer(a, 'pointerdown', { pointerType: 'mouse', button: 0, ctrlKey: true, clientX: 5, clientY: 5 });
      right(a, 5, 5);
      const first = menus()[0];
      vi.advanceTimersByTime(HoldMs);
      expect(menus()).toHaveLength(1);
      expect(menus()[0]).toBe(first);
      expect(first.isConnected).toBe(true);
    } finally {
      KeyPlatform.mac = mac;
    }
  });
});

describe('a hold and other pointers', () => {
  it('a second finger’s press cancels the hold; another pointer’s moves and release do not', () => {
    vi.useFakeTimers();
    const { rowEl } = setup();
    const a = rowEl('a.txt');
    pointer(a, 'pointerdown', { pointerType: 'touch', pointerId: 1, clientX: 20, clientY: 30 });
    pointer(a, 'pointerdown', { pointerType: 'touch', pointerId: 2, clientX: 80, clientY: 30 });
    vi.advanceTimersByTime(HoldMs);
    expect(menus()).toHaveLength(0);
    pointer(a, 'pointerup', { pointerType: 'touch', pointerId: 2 });
    pointer(a, 'pointerup', { pointerType: 'touch', pointerId: 1 });
    // one finger held while a stray pointer moves far and lifts: the hold stands
    pointer(a, 'pointerdown', { pointerType: 'touch', pointerId: 3, clientX: 20, clientY: 30 });
    pointer(a, 'pointermove', { pointerType: 'mouse', pointerId: 9, clientX: 300, clientY: 300 });
    pointer(a, 'pointerup', { pointerType: 'mouse', pointerId: 9 });
    vi.advanceTimersByTime(HoldMs);
    expect(menus()).toHaveLength(1);
  });
});

describe('a hold with a pen', () => {
  it('holds as touch does', () => {
    vi.useFakeTimers();
    const { rowEl } = setup();
    pointer(rowEl('a.txt'), 'pointerdown', { pointerType: 'pen', clientX: 20, clientY: 30 });
    vi.advanceTimersByTime(HoldMs);
    expect(labels()).toEqual(['open a.txt', 'rename']);
  });
});
