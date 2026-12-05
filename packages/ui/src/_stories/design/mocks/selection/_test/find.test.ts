/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Find, headless: the query box, captions with counts, Show all, a pick, a row's menu, a newer query cancelling.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createFindPanel, type FindPanel, sampleSources } from '../find.js';
import { makeMenus } from '../kinds.js';
import { Store } from '../store.js';

let store: Store;
let panel: FindPanel;

beforeEach(() => {
  vi.useFakeTimers();
  store = new Store();
  panel = createFindPanel(store, makeMenus(store), { sources: sampleSources(store) });
  document.body.append(panel.el);
});
afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  panel.dispose();
  document.body.innerHTML = '';
  vi.useRealTimers();
});

const type = async (text: string, ms = 200) => {
  panel.input.value = text;
  panel.input.dispatchEvent(new Event('input'));
  await vi.advanceTimersByTimeAsync(ms);
};
const captions = () => [...panel.el.querySelectorAll('[data-caption]')].map((c) => c.textContent);
const rows = (): HTMLElement[] => [...panel.el.querySelectorAll<HTMLElement>('[data-row]')];
const hint = () => panel.el.querySelector('.mk-find-hint')!.textContent;
const key = (k: string, init: KeyboardEventInit = {}) =>
  panel.input.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init }));
const menu = () => document.querySelector<HTMLElement>('[role="menu"]');

describe('find', () => {
  it('says what it finds before a query, then groups the answers under captions with their counts', async () => {
    expect(hint()).toContain('Type to find');
    await type('t');
    expect(captions()).toEqual(['Files9', 'Symbols10']);
    expect(hint()).toBe('19 found');
  });

  it('says Searching… until the slow source answers, and searches a frame after the last key', async () => {
    panel.input.value = 'main';
    panel.input.dispatchEvent(new Event('input'));
    await vi.advanceTimersByTimeAsync(10);
    expect(hint()).toContain('Type to find');
    await vi.advanceTimersByTimeAsync(10);
    expect(hint()).toBe('Searching…');
    await vi.advanceTimersByTimeAsync(130);
    expect(captions()).toEqual(['Files1', 'Symbols2']);
  });

  it('cancels the search before when the query changes', async () => {
    panel.input.value = 'main';
    panel.input.dispatchEvent(new Event('input'));
    await vi.advanceTimersByTimeAsync(40);
    expect(hint()).toBe('Searching…');
    await type('util', 0);
    await vi.advanceTimersByTimeAsync(200);
    expect(rows().map((r) => r.textContent)).toEqual(expect.not.arrayContaining([expect.stringContaining('main.ts')]));
    expect(captions()).toEqual(['Files1', 'Symbols2']);
  });

  it('shows eight rows a group, then Show all', async () => {
    await type('t');
    const files = () => rows().filter((r) => r.dataset.kind === 'file' || r.dataset.kind === 'folder');
    expect(files()).toHaveLength(8);
    const all = panel.el.querySelector<HTMLElement>('[data-show-all="files"]')!;
    expect(all.textContent).toBe('Show all 9');
    expect(panel.el.querySelector('[data-show-all="symbols"]')!.textContent).toBe('Show all 10');
    all.click();
    expect(files()).toHaveLength(9);
    expect(panel.el.querySelector('[data-show-all="files"]')).toBeNull();
    expect(panel.el.querySelector('[data-show-all="symbols"]')).not.toBeNull();
  });

  it('a prefix finds in one source alone', async () => {
    await type('@parse');
    expect(captions()).toEqual(['Symbols12']);
    await type('/main');
    expect(captions()).toEqual(['Files1']);
    await type('@');
    expect(captions()).toEqual([]);
    expect(hint()).toBe('Type after the prefix.');
    await type('zzzz');
    expect(hint()).toBe('Nothing found.');
  });

  it('a pick (Enter, a click) selects the answer’s file and says so; the arrows move over the rows', async () => {
    await type('/main');
    key('Enter');
    expect([...store.selection]).toEqual(['source/main.ts']);
    expect(store.message).toBe('Picked main.ts');
    await type('@render_');
    expect(rows()[0].hasAttribute('data-focus')).toBe(true);
    key('ArrowDown');
    expect(rows()[0].hasAttribute('data-focus')).toBe(false);
    expect(rows()[1].hasAttribute('data-focus')).toBe(true);
    expect(panel.input.getAttribute('aria-activedescendant')).toBe(rows()[1].id);
    key('ArrowUp');
    rows()[0].click();
    expect([...store.selection]).toEqual(['docs/notes.txt']);
    expect(store.message).toBe('Picked Render_notes');
  });

  it('a row’s menu: its ⋯, a right-click and Shift+F10, by the answer’s kind', async () => {
    await type('/main');
    (rows()[0].querySelector('.mk-more') as HTMLElement).click();
    expect(menu()!.querySelector('[role="presentation"][title]')!.getAttribute('title')).toBe('Source › main.ts');
    menu()!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await type('@parse_main');
    rows()[0].dispatchEvent(
      new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 10, clientY: 10 }),
    );
    expect(
      [...menu()!.querySelectorAll('[role="menuitem"]')].map((r) => r.querySelector('[class*="label"]')!.textContent),
    ).toEqual(['Go to definition', 'Find references', 'Copy name']);
    menu()!.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    key('F10', { shiftKey: true });
    expect(menu()).not.toBeNull();
  });

  it('Escape clears the query, and is then left to the menu', async () => {
    await type('main');
    key('Escape');
    await vi.advanceTimersByTimeAsync(50);
    expect(panel.input.value).toBe('');
    expect(rows()).toHaveLength(0);
    const e = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
    panel.input.dispatchEvent(e);
    expect(e.defaultPrevented).toBe(false);
  });
});
