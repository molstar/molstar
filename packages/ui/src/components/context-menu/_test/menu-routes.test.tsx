/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { createRoot } from '../../../dom/index.js';
import { DragSlopPx } from '../context-menu.js';
import { HoldMs, installMenuRoutes, type MenuRoutesOptions, openRouteMenu } from '../menu-routes.js';
import { ContextMenus, type MenuRow } from '../routes.js';

interface Thing {
  readonly kind: string;
  readonly id: string;
}

const row = (id: string, run: () => void = () => {}): MenuRow => ({ id, label: id, run });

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

const menus = () => [...document.querySelectorAll<HTMLElement>('[role="menu"]')];
const labels = () => [...(menus()[0]?.querySelectorAll('[role^="menuitem"]') ?? [])].map((r) => r.textContent);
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
    expect(menus()[0].style.transform).toBe('translate(12px, 124px)');
    right(a, 0, 0);
    expect(menus()).toHaveLength(1);
    expect(menus()[0].style.transform).toBe('translate(12px, 124px)');
    menus()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(menus()).toHaveLength(0);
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

  it('a menu closing after another opened leaves the other', () => {
    const { root, menus: model, rowEl, ran } = setup();
    const closeA = openRouteMenu(root, model, { kind: 'file', id: 'a.txt' }, { x: 0, y: 0 })!;
    const closedB = vi.fn();
    openRouteMenu(root, model, { kind: 'file', id: 'b.txt' }, { x: 0, y: 0 }, { onClose: closedB });
    closeA();
    expect(labels()).toEqual(['open b.txt', 'rename']);
    expect(closedB).not.toHaveBeenCalled();
    // a target with no menu leaves the open one
    expect(openRouteMenu(root, model, { kind: 'none', id: 'x' }, { x: 0, y: 0 })).toBeUndefined();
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
