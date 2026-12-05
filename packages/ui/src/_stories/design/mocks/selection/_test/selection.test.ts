/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection mocks, headless: each gesture once, with the browser's event order.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { KeyPlatform } from '../../../../../commands/keys.js';
import { Css } from '../dom.js';
import { createWorkbench, type Workbench } from '../workbench.js';

const mac = KeyPlatform.mac;
let wb: Workbench;

beforeEach(() => {
  KeyPlatform.mac = false;
});
afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  wb?.dispose();
  document.body.innerHTML = '';
  KeyPlatform.mac = mac;
  vi.useRealTimers();
});

const mount = (options = {}) => {
  wb = createWorkbench(options);
  document.body.append(wb.el);
  return wb;
};
const row = (view: HTMLElement, key: string) => view.querySelector<HTMLElement>(`[data-key="${CSS.escape(key)}"]`)!;
const picked = (view: HTMLElement, key: string) => row(view, key).getAttribute('aria-selected') === 'true';
const sel = () => [...wb.store.selection].sort();

/** A press as a browser orders it: pointer, mouse, then the click. */
function press(el: Element, init: MouseEventInit & { pointerType?: string } = {}) {
  const ev = (type: string) => {
    const e = new MouseEvent(type, { bubbles: true, cancelable: true, button: 0, ...init });
    Object.defineProperty(e, 'pointerType', { value: init.pointerType ?? 'mouse' });
    el.dispatchEvent(e);
  };
  for (const t of ['pointerdown', 'mousedown', 'pointerup', 'mouseup', 'click']) ev(t);
}
const key = (el: Element, k: string, init: KeyboardEventInit = {}) => {
  const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init });
  el.dispatchEvent(e);
  return e;
};
const over = (el: Element) => el.dispatchEvent(new MouseEvent('pointerover', { bubbles: true }));
const menu = () => document.querySelector<HTMLElement>('[role="menu"]');
const titleOf = () => menu()?.querySelector('[role="presentation"][title]')?.getAttribute('title');
const rowsOf = (el: Element) => [...el.querySelectorAll('[role="menuitem"]')];
const labelOf = (r: Element) => r.querySelector('[class*="label"]')?.textContent ?? '';
const labels = () => rowsOf(menu()!).map(labelOf);

describe('the grammar', () => {
  it('click selects one, Mod toggles, and the members are lit in both lists and on the canvas', () => {
    mount();
    press(row(wb.list.el, 'docs/notes.txt'));
    expect(sel()).toEqual(['docs/notes.txt']);
    press(row(wb.list.el, 'docs/plan.txt'), { ctrlKey: true });
    expect(sel()).toEqual(['docs/notes.txt', 'docs/plan.txt']);
    press(row(wb.list.el, 'docs/notes.txt'), { ctrlKey: true });
    expect(sel()).toEqual(['docs/plan.txt']);
    // lit in the tree (open), the list and on the canvas
    expect(picked(wb.tree.el, 'docs/plan.txt')).toBe(true);
    expect(picked(wb.list.el, 'docs/plan.txt')).toBe(true);
    expect(row(wb.canvas, 'docs/plan.txt#0').hasAttribute('data-selected')).toBe(true);
    expect(row(wb.canvas, 'docs/notes.txt#0').hasAttribute('data-selected')).toBe(false);
  });

  it('Shift selects the shown rows from the anchor, over the filter; no anchor acts as a click', () => {
    mount();
    press(row(wb.list.el, 'docs/todo.txt'), { shiftKey: true });
    expect(sel()).toEqual(['docs/todo.txt']);
    wb.filter.value = 'txt';
    wb.filter.dispatchEvent(new Event('input'));
    // docs/todo.txt .. archive/draft.txt in list order: the filtered rows only
    const shown = wb.list.rowKeys;
    expect(shown.every((k) => k.endsWith('.txt'))).toBe(true);
    press(row(wb.list.el, shown[0]));
    press(row(wb.list.el, shown[shown.length - 1]), { shiftKey: true });
    expect(sel()).toEqual([...shown].sort());
    expect(sel()).not.toContain('pictures/cover.png');
  });

  it('Mod+A selects the shown rows, Escape clears and then goes on', () => {
    mount();
    wb.list.el.focus();
    expect(key(wb.list.el, 'a', { ctrlKey: true }).defaultPrevented).toBe(true);
    expect(sel().length).toBe(12);
    expect(key(wb.list.el, 'Escape').defaultPrevented).toBe(true);
    expect(sel()).toEqual([]);
    // already empty: not taken, so the next rung gets it
    expect(key(wb.list.el, 'Escape').defaultPrevented).toBe(false);
  });

  it('a text field keeps its own keys', () => {
    mount();
    press(row(wb.list.el, 'docs/notes.txt'));
    expect(key(wb.filter, 'a', { ctrlKey: true }).defaultPrevented).toBe(false);
    expect(key(wb.filter, 'Escape').defaultPrevented).toBe(false);
    expect(sel().length).toBe(1);
  });

  it('the canvas: Shift adds, Mod toggles, the empty canvas clears; a hover lights the row both ways', () => {
    mount();
    press(row(wb.canvas, 'docs/notes.txt#0'));
    expect(sel()).toEqual(['docs/notes.txt']);
    press(row(wb.canvas, 'docs/plan.txt#0'), { shiftKey: true });
    expect(sel()).toEqual(['docs/notes.txt', 'docs/plan.txt']);
    press(row(wb.canvas, 'docs/notes.txt#0'), { ctrlKey: true });
    expect(sel()).toEqual(['docs/plan.txt']);
    press(wb.canvas);
    expect(sel()).toEqual([]);

    over(row(wb.canvas, 'source/main.ts#0'));
    expect(row(wb.list.el, 'source/main.ts').hasAttribute('data-hover')).toBe(true);
    expect(row(wb.list.el, 'source/util.ts').hasAttribute('data-hover')).toBe(false);
    over(row(wb.list.el, 'pictures/map.png'));
    expect(row(wb.canvas, 'pictures/map.png#0').hasAttribute('data-hover')).toBe(true);
  });

  it('a folder opens by its chevron without picking, and its members are lit when it is selected', () => {
    mount();
    expect(wb.tree.el.querySelector('[data-key="source/main.ts"]')).toBeNull();
    press(row(wb.tree.el, 'f:source').querySelector('[data-chevron]')!);
    expect(wb.tree.el.querySelector('[data-key="source/main.ts"]')).not.toBeNull();
    expect(sel()).toEqual([]);
    press(row(wb.tree.el, 'f:source'));
    expect(row(wb.tree.el, 'source/main.ts').hasAttribute('data-lit')).toBe(true);
    expect(row(wb.canvas, 'source/main.ts#0').hasAttribute('data-selected')).toBe(true);
  });
});

describe('the selection bar', () => {
  const bar = () => wb.el.querySelector<HTMLElement>('.mk-bar')!;
  const btn = (part: string) =>
    bar().querySelector<HTMLElement>(`[data-${part.includes('=') ? part.replace('=', '="') + '"' : part}]`)!;

  it('shows its count and words, hides with nothing, clears with ✕', () => {
    mount({ bar: true });
    expect(bar().hidden).toBe(true);
    press(row(wb.list.el, 'docs/notes.txt'));
    press(row(wb.list.el, 'docs/plan.txt'), { ctrlKey: true });
    expect(bar().hidden).toBe(false);
    expect(btn('part=label').textContent).toContain('2');
    expect(btn('part=label').textContent).toBe('2\u00a0files');
    press(btn('part=clear'));
    expect(sel()).toEqual([]);
    expect(bar().hidden).toBe(true);
  });

  it('narrows a mixed set to a kind, with its count', () => {
    mount({ bar: true });
    press(row(wb.tree.el, 'f:docs'));
    press(row(wb.tree.el, 'docs/plan.txt'), { ctrlKey: true });
    press(row(wb.tree.el, 'docs/todo.txt'), { ctrlKey: true });
    expect(btn('narrow=file').textContent).toBe('Narrow to files 2');
    expect(btn('narrow=folder').textContent).toBe('Narrow to folders 1');
    press(btn('narrow=file'));
    expect(sel()).toEqual(['docs/plan.txt', 'docs/todo.txt']);
    // one kind left: nothing to narrow
    expect(bar().querySelector('[data-narrow]')).toBeNull();
  });

  it('two actions: a greyed one gives its reason and does not run; it runs once it can', () => {
    mount({ bar: true });
    press(row(wb.list.el, 'docs/notes.txt'));
    const compare = btn('action=compare');
    expect(compare.getAttribute('aria-disabled')).toBe('true');
    expect(compare.title).toBe('Pick exactly two items');
    press(compare);
    expect(wb.store.message).toBe('');
    press(row(wb.list.el, 'docs/plan.txt'), { ctrlKey: true });
    press(btn('action=compare'));
    expect(wb.store.message).toBe('Compare: 2 items');
    // an archived file: Archive says why
    press(row(wb.list.el, 'archive/draft.txt'), { ctrlKey: true });
    expect(btn('action=archive').title).toBe('Some are already archived');
  });

  it('⋯ opens the selection’s menu', () => {
    mount({ bar: true, menus: true });
    press(row(wb.list.el, 'docs/notes.txt'));
    press(btn('part=more'));
    expect(titleOf()).toBe('1 items selected');
  });
});

describe('the context menu', () => {
  it('routes by kind: a tree row, a list row, a legend entry and a shape give the kind’s menu', () => {
    mount({ menus: true });
    const open = (el: Element) => {
      el.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 30, clientY: 40 }));
      const t = titleOf();
      const l = labels();
      menu()!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
      return [t, l] as const;
    };
    const [fileTitle, fileRows] = open(row(wb.tree.el, 'docs/notes.txt'));
    expect(fileTitle).toBe('Docs › notes.txt');
    expect(open(row(wb.list.el, 'docs/notes.txt'))[1]).toEqual(fileRows);
    const [folderTitle, folderRows] = open(row(wb.legend, 'f:docs'));
    expect(folderTitle).toBe('Docs');
    expect(open(row(wb.tree.el, 'f:docs'))[1]).toEqual(folderRows);
    expect(folderRows).not.toEqual(fileRows);
    const [shapeTitle, shapeRows] = open(row(wb.canvas, 'docs/notes.txt#0'));
    expect(shapeTitle).toBe('Docs › notes.txt › Shape 1');
    expect(shapeRows).toContain('Bring to front');
  });

  it('shows nine rows then More…, whose submenu holds the rest; a contributor’s row is merged after its row', () => {
    mount({ menus: true });
    row(wb.tree.el, 'docs/notes.txt').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    const rows = labels();
    expect(rows).toHaveLength(10);
    expect(rows[2]).toBe('Rename');
    expect(rows[3]).toBe('Share');
    expect(rows[9]).toBe('More…');
    (menu()!.querySelectorAll('[role="menuitem"]')[9] as HTMLElement).click();
    const fly = [...document.querySelectorAll('[role="menu"]')].pop()!;
    expect(rowsOf(fly).map(labelOf)).toEqual(['Compress', 'Export…', 'Delete']);
  });

  it('greys a row with its reason and does not run it', () => {
    mount({ menus: true });
    row(wb.list.el, 'archive/draft.txt').dispatchEvent(
      new MouseEvent('contextmenu', { bubbles: true, cancelable: true }),
    );
    const rename = [...menu()!.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((r) =>
      r.textContent!.startsWith('Rename'),
    )!;
    expect(rename.getAttribute('aria-disabled')).toBe('true');
    expect(rename.getAttribute('aria-description')).toBe('Archived items are read-only');
    rename.click();
    expect(wb.store.message).toBe('');
    expect(menu()).not.toBeNull();
  });

  it('is the selection’s menu on a selected thing, so a row acts on the set', () => {
    mount({ menus: true });
    press(row(wb.list.el, 'docs/notes.txt'));
    press(row(wb.list.el, 'docs/plan.txt'), { ctrlKey: true });
    row(wb.canvas, 'docs/plan.txt#0').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    expect(titleOf()).toBe('2 items selected');
    const archive = [...menu()!.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((r) =>
      r.textContent!.startsWith('Archive'),
    )!;
    expect(archive.textContent).toContain('Archive 2 items');
    archive.click();
    expect(wb.store.message).toBe('Archive 2 items: 2 items');
    // not selected: its own menu
    row(wb.list.el, 'source/main.ts').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true }));
    expect(titleOf()).toBe('Source › main.ts');
  });

  it('widens and narrows in the title row and on Alt+↑ ↓, at the same point, lighting what it is for', () => {
    mount({ menus: true });
    row(wb.canvas, 'docs/notes.txt#0').dispatchEvent(
      new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 50, clientY: 60 }),
    );
    expect(titleOf()).toBe('Docs › notes.txt › Shape 1');
    const left = () => menu()!.style.left;
    const at = left();
    key(menu()!, 'ArrowUp', { altKey: true });
    expect(titleOf()).toBe('Docs › notes.txt');
    expect(labels()).toContain('Open');
    expect(left()).toBe(at);
    // the file's row is lit by the menu's target
    expect(row(wb.list.el, 'docs/notes.txt').hasAttribute('data-hover')).toBe(true);
    key(menu()!, 'ArrowUp', { altKey: true });
    expect(titleOf()).toBe('Docs');
    expect(row(wb.canvas, 'docs/plan.txt#0').hasAttribute('data-hover')).toBe(true);
    // at the top: nothing to widen to
    key(menu()!, 'ArrowUp', { altKey: true });
    expect(titleOf()).toBe('Docs');
    // the title row's button
    const narrow = menu()!.querySelector<HTMLElement>('[data-step="narrow"]')!;
    expect(narrow.getAttribute('aria-label')).toBe('Narrow to file (Alt+↓)');
    narrow.click();
    expect(titleOf()).toBe('Docs › notes.txt');
    key(menu()!, 'ArrowDown', { altKey: true });
    expect(titleOf()).toBe('Docs › notes.txt › Shape 1');
    // closed: nothing is lit
    key(menu()!, 'Escape');
    expect(menu()).toBeNull();
    expect(wb.store.hovered).toBeUndefined();
  });

  it('opens under the focused row on the menu key and Shift+F10', () => {
    mount({ menus: true });
    wb.list.el.focus();
    key(wb.list.el, 'ArrowDown');
    key(wb.list.el, 'ContextMenu');
    expect(titleOf()).toBe('Docs › notes.txt');
    key(menu()!, 'Escape');
    key(wb.list.el, 'F10', { shiftKey: true });
    expect(titleOf()).toBe('Docs › notes.txt');
  });

  it('opens on a held touch press, which picks nothing, and not on a short press or a drag', () => {
    vi.useFakeTimers();
    mount({ menus: true });
    const target = row(wb.list.el, 'docs/notes.txt');
    const ev = (type: string, init: MouseEventInit = {}) => {
      const e = new MouseEvent(type, { bubbles: true, cancelable: true, ...init });
      Object.defineProperty(e, 'pointerType', { value: 'touch' });
      target.dispatchEvent(e);
    };
    // a short press is a click
    ev('pointerdown', { clientX: 5, clientY: 5 });
    vi.advanceTimersByTime(200);
    ev('pointerup');
    ev('click');
    expect(menu()).toBeNull();
    expect(sel()).toEqual(['docs/notes.txt']);
    wb.store.port.clear();
    // a drag past the slop is not a hold
    ev('pointerdown', { clientX: 5, clientY: 5 });
    ev('pointermove', { clientX: 5, clientY: 20 });
    vi.advanceTimersByTime(600);
    ev('pointerup');
    expect(menu()).toBeNull();
    // a hold
    ev('pointerdown', { clientX: 5, clientY: 5 });
    vi.advanceTimersByTime(499);
    expect(menu()).toBeNull();
    vi.advanceTimersByTime(2);
    expect(titleOf()).toBe('Docs › notes.txt');
    ev('pointerup');
    ev('click');
    expect(sel()).toEqual([]);
  });
});

describe('how a selection is drawn', () => {
  // jsdom drops `var()` values from computed styles: read what the mock's own sheet declares for an element
  // (the rules in source order, a later one over an earlier; the state selectors :hover and :focus-visible skipped)
  const rules = [...Css.matchAll(/([^{}]+)\{([^{}]*)\}/g)].map(([, sel, body]) => ({
    sels: sel.split(',').map((x) => x.trim()),
    decl: Object.fromEntries(
      body
        .split(';')
        .map((d) => d.split(/:(.+)/).map((x) => x?.trim()))
        .filter(([k, v]) => k && v),
    ) as Record<string, string>,
  }));
  const declared = (el: Element) => {
    const out: Record<string, string> = {};
    for (const r of rules) {
      if (!r.sels.some((q) => !/:hover|:focus/.test(q) && el.matches(q))) continue;
      for (const [k, v] of Object.entries(r.decl)) {
        out[k] = v;
      }
    }
    return out;
  };
  const style = (el: Element) => {
    const d = declared(el);
    return {
      background: d.background ?? '',
      borderTopWidth: d.border ?? d['border-top'] ?? '',
      boxShadow: d['box-shadow'] ?? '',
      outlineStyle: d.outline ?? '',
      marginTop: d.margin ?? '',
      marginBottom: d.margin ?? '',
    };
  };

  it('a member row has the selected fill only: no border, no box, no accent edge, and members meet without a gap', () => {
    mount();
    press(row(wb.list.el, 'docs/notes.txt'));
    press(row(wb.list.el, 'docs/plan.txt'), { ctrlKey: true });
    const [a, b] = ['docs/notes.txt', 'docs/plan.txt'].map((k) => row(wb.list.el, k));
    for (const r of [a, b]) {
      const s = style(r);
      expect(r.getAttribute('aria-selected')).toBe('true');
      expect(s.background).toContain('--msui-control-active');
      expect(s.borderTopWidth).toBe('');
      expect(['', 'none']).toContain(s.boxShadow);
      expect(['', 'none']).toContain(s.outlineStyle);
      expect(s.marginTop).toBe('');
      expect(s.marginBottom).toBe('');
    }
    expect(a.nextElementSibling).toBe(b);
  });

  it('a lit row (an item of a selected folder, a hover from the canvas) has the hover fill, never an edge', () => {
    mount();
    press(row(wb.tree.el, 'f:source').querySelector('[data-chevron]')!);
    press(row(wb.tree.el, 'f:source'));
    const item = row(wb.tree.el, 'source/main.ts');
    expect(item.hasAttribute('data-lit')).toBe(true);
    expect(style(item).background).toContain('--msui-control-hover');
    expect(['', 'none']).toContain(style(item).boxShadow);
    expect(['', 'none']).toContain(style(item).outlineStyle);

    press(wb.canvas);
    over(row(wb.canvas, 'pictures/map.png#0'));
    const lit = row(wb.list.el, 'pictures/map.png');
    expect(lit.hasAttribute('data-hover')).toBe(true);
    expect(style(lit).background).toContain('--msui-control-hover');
    expect(['', 'none']).toContain(style(lit).boxShadow);
  });

  it('the focus ring is on one row, from the keyboard only, by :focus-visible; the anchor has no mark', () => {
    mount();
    const list = wb.list.el;
    press(row(list, 'docs/notes.txt'));
    expect(list.querySelectorAll('[data-focus]').length).toBe(0); // a press: no ring
    key(list, 'ArrowDown');
    expect([...list.querySelectorAll('[data-focus]')].map((r) => (r as HTMLElement).dataset.key)).toEqual([
      wb.list.rowKeys[wb.list.rowKeys.indexOf('docs/notes.txt') + 1],
    ]);
    key(list, 'ArrowDown');
    expect(list.querySelectorAll('[data-focus]').length).toBe(1);
    // the anchor (the pressed row) carries nothing of its own
    expect(row(list, 'docs/notes.txt').getAttributeNames().sort()).toEqual(
      ['aria-selected', 'class', 'data-key', 'data-kind', 'role', 'style', 'data-cursor'].filter((n) =>
        row(list, 'docs/notes.txt').hasAttribute(n),
      ),
    );
    expect(row(list, 'docs/notes.txt').hasAttribute('data-focus')).toBe(false);
    // the ring's rule: focus-visible on the list, an inset shadow, on the ringed row only
    const css = wb.el.querySelector('style')!.textContent!;
    expect(css).toMatch(/\.mk-rows:focus-visible \.mk-row\[data-focus\] \{ box-shadow: inset 0 0 0 1px/);
    expect(css).not.toMatch(/\.mk-row\[data-focus\] \{ outline/);
    press(row(list, 'docs/plan.txt'));
    expect(list.querySelectorAll('[data-focus]').length).toBe(0);
  });
});
