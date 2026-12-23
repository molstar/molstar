/** @jsxImportSource @molstar/ui/dom */
// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { State } from '@molstar/core/reactive';
import { afterAll, afterEach, describe, expect, it, vi } from 'vitest';
import path from 'node:path';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { showPopovers } from '../../../testing/popovers.js';
import { applyGeneratedSheet } from '../../../testing/sheet.js';
import { selectLoader } from '../../segmented/select-load.js';
import { type TabItem, TabStrip, type TabStripProps } from '../tabs.js';

// A part's tabs (tabs §1): the tab list, its keys, the panels kept, a hidden tab, the overflow.

// jsdom has no popover API: the menu's floating layer shown, so its rows take the focus
afterAll(showPopovers());

let disposers: (() => void)[] = [];

afterEach(() => {
  for (const m of document.querySelectorAll('[role=menu]'))
    m.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

const key = (el: Element, k: string) => el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true }));

function mount(props: Partial<TabStripProps> & { tabs: readonly TabItem[]; value: State<string> }) {
  const built: string[] = [];
  const container = document.createElement('div');
  container.className = 'msui-root';
  document.body.append(container);
  disposers.push(
    render(
      () => (
        <TabStrip
          aria-label="Sections"
          panel={(id) => {
            built.push(id);
            return (
              <div data-body={id}>
                <button type="button">{`In ${id}`}</button>
              </div>
            );
          }}
          {...props}
        />
      ),
      container,
    ),
  );
  flush();
  const list = container.querySelector<HTMLElement>('[role=tablist]')!;
  const tabs = [...container.querySelectorAll<HTMLButtonElement>('[role=tab]')];
  const shownPanel = () =>
    [...container.querySelectorAll<HTMLElement>('[role=tabpanel]')].filter(
      (p) => (p.parentElement as HTMLElement).style.display !== 'none',
    );
  return { container, list, tabs, built, shownPanel };
}

const three: TabItem[] = [
  { id: 'a', label: 'Alpha' },
  { id: 'b', label: 'Beta', icon: 'box' },
  { id: 'c', label: 'Gamma' },
];

describe('TabStrip', () => {
  it('is a tab list of tabs, the selected one’s panel labelled by its tab, that tab controlling it', () => {
    const value = state('b');
    const { list, tabs, shownPanel } = mount({ tabs: three, value });
    expect(list.getAttribute('aria-label')).toBe('Sections');
    expect(tabs.map((t) => t.textContent)).toEqual(['Alpha', 'Beta', 'Gamma']);
    expect(tabs.map((t) => t.dataset.tab)).toEqual(['a', 'b', 'c']);
    expect(tabs.map((t) => t.getAttribute('aria-selected'))).toEqual(['false', 'true', 'false']);
    expect(tabs[1].querySelector('svg')).not.toBeNull();
    const [panel] = shownPanel();
    expect(panel.getAttribute('aria-labelledby')).toBe(tabs[1].id);
    expect(tabs[1].getAttribute('aria-controls')).toBe(panel.id);
    // a panel never built is controlled by no tab (no reference to an element that is not there)
    expect(tabs[0].hasAttribute('aria-controls')).toBe(false);
  });

  it('builds a panel the first time its tab is selected and keeps it; the others never built', () => {
    const value = state('a');
    const { tabs, built, shownPanel } = mount({ tabs: three, value });
    expect(built).toEqual(['a']);
    const first = shownPanel()[0];
    tabs[1].click();
    flush();
    expect(value.value).toBe('b');
    expect(built).toEqual(['a', 'b']);
    tabs[0].click();
    flush();
    expect(built).toEqual(['a', 'b']);
    expect(shownPanel()).toEqual([first]);
  });

  it('is one Tab stop: ← → (wrapping), Home and End move the focus, never the selection; a press selects', () => {
    const value = state('a');
    const { tabs } = mount({ tabs: three, value });
    expect(tabs.map((t) => t.tabIndex)).toEqual([0, -1, -1]);
    tabs[0].focus();
    key(tabs[0], 'ArrowRight');
    expect(document.activeElement).toBe(tabs[1]);
    key(tabs[1], 'End');
    expect(document.activeElement).toBe(tabs[2]);
    key(tabs[2], 'ArrowRight');
    expect(document.activeElement).toBe(tabs[0]);
    key(tabs[0], 'ArrowLeft');
    expect(document.activeElement).toBe(tabs[2]);
    key(tabs[2], 'Home');
    expect(document.activeElement).toBe(tabs[0]);
    key(tabs[0], 'ArrowDown');
    expect(document.activeElement).toBe(tabs[0]);
    // manual activation: the focus moved, the selection did not; Enter or Space is the button's press
    key(tabs[0], 'ArrowRight');
    flush();
    expect(value.value).toBe('a');
    tabs[1].click();
    flush();
    expect(value.value).toBe('b');
    expect(tabs[1].getAttribute('aria-selected')).toBe('true');
  });

  it('comes back in on the selected tab after the focus left the strip', async () => {
    const value = state('a');
    const { tabs, container } = mount({ tabs: three, value });
    tabs[0].focus();
    key(tabs[0], 'End');
    const inside = container.querySelector<HTMLElement>('[data-body] button')!;
    inside.focus();
    await Promise.resolve();
    expect(tabs.map((t) => t.tabIndex)).toEqual([0, -1, -1]);
  });

  it('names an icon-only tab by its label, said in its tip; a disabled tab is reached, never selected, its reason its tip', () => {
    const value = state('a');
    const tabs: TabItem[] = [
      { id: 'a', label: 'Alpha', icon: 'box' },
      { id: 'b', label: 'Beta', icon: 'cone', disabled: 'Nothing loaded' },
      { id: 'c', label: 'Gamma', icon: 'circle' },
    ];
    const { container, tabs: els } = mount({ tabs, value, iconOnly: true });
    expect(container.firstElementChild!.hasAttribute('data-icons')).toBe(true);
    expect(els.map((t) => t.getAttribute('aria-label'))).toEqual(['Alpha', 'Beta', 'Gamma']);
    expect(els.map((t) => t.dataset.tip)).toEqual(['Alpha', 'Nothing loaded', 'Gamma']);
    expect(els[0].textContent).toBe('');
    expect(els[1].getAttribute('aria-disabled')).toBe('true');
    els[0].focus();
    key(els[0], 'ArrowRight');
    expect(document.activeElement).toBe(els[1]);
    els[1].click();
    flush();
    expect(value.value).toBe('a');
  });

  it('a hidden tab takes no place and is skipped by the arrows; the others keep theirs', () => {
    const value = state('a');
    const gone = state(true);
    const { tabs } = mount({ tabs: [three[0], { ...three[1], hidden: gone }, three[2]], value });
    expect(tabs.map((t) => t.hidden)).toEqual([false, true, false]);
    tabs[0].focus();
    key(tabs[0], 'ArrowRight');
    expect(document.activeElement).toBe(tabs[2]);
    gone.set(false);
    flush();
    expect(tabs.map((t) => t.hidden)).toEqual([false, false, false]);
    expect(tabs.map((t) => t.textContent)).toEqual(['Alpha', 'Beta', 'Gamma']);
  });

  it('the selected tab hidden: the first shown tab not disabled is selected, written to the value; the focus goes to it', () => {
    const value = state('b');
    const gone = state(false);
    const tabs: TabItem[] = [
      { id: 'a', label: 'Alpha', disabled: true },
      { id: 'b', label: 'Beta', hidden: gone },
      { id: 'c', label: 'Gamma' },
    ];
    const { tabs: els, shownPanel } = mount({ tabs, value });
    els[1].focus();
    gone.set(true);
    flush();
    expect(value.value).toBe('c');
    expect(els[2].getAttribute('aria-selected')).toBe('true');
    expect(shownPanel().map((p) => p.querySelector('[data-body]')!.getAttribute('data-body'))).toEqual(['c']);
    expect(document.activeElement).toBe(els[2]);
  });

  it('the selected tab hidden with the focus in its panel: the focus goes to the tab selected in its place', () => {
    const value = state('b');
    const gone = state(false);
    const { tabs, container } = mount({ tabs: [three[0], { ...three[1], hidden: gone }, three[2]], value });
    container.querySelector<HTMLElement>('[data-body="b"] button')!.focus();
    gone.set(true);
    flush();
    expect(value.value).toBe('a');
    expect(document.activeElement).toBe(tabs[0]);
  });

  it('a tab the focus left for the page, then hidden, does not pull the focus back into the strip', () => {
    const value = state('a');
    const gone = state(false);
    const { tabs } = mount({ tabs: [three[0], { ...three[1], hidden: gone }, three[2]], value });
    tabs[1].focus();
    tabs[1].blur();
    expect(document.activeElement).toBe(document.body);
    gone.set(true);
    flush();
    expect(document.activeElement).toBe(document.body);
  });

  it('a disabled value is never the selection: the first shown tab not disabled is', () => {
    const value = state('a');
    const { tabs } = mount({ tabs: [{ ...three[0], disabled: 'Not yet' }, three[1], three[2]], value });
    expect(value.value).toBe('b');
    expect(tabs.map((t) => t.getAttribute('aria-selected'))).toEqual(['false', 'true', 'false']);
  });

  it('a value naming no shown tab at the start is the first shown one', () => {
    const value = state('nothing');
    mount({ tabs: [{ ...three[0], hidden: true }, three[1], three[2]], value });
    expect(value.value).toBe('b');
  });

  it('a panel hidden with the focus in it (the value set elsewhere) gives the focus to the selected tab', () => {
    const value = state('a');
    const { tabs, container } = mount({ tabs: three, value });
    container.querySelector<HTMLElement>('[data-body="a"] button')!.focus();
    value.set('c');
    flush();
    expect(document.activeElement).toBe(tabs[2]);
  });
});

/** A strip whose resize the test fires, each tab `width` px, the "More tabs" button 28. */
function measured(props: Partial<TabStripProps> & { tabs: readonly TabItem[]; value: State<string> }, width = 80) {
  const callbacks: ResizeObserverCallback[] = [];
  vi.stubGlobal(
    'ResizeObserver',
    class {
      constructor(fn: ResizeObserverCallback) {
        callbacks.push(fn);
      }
      observe() {}
      unobserve() {}
      disconnect() {}
    },
  );
  const m = mount(props);
  for (const t of m.tabs) t.getBoundingClientRect = () => ({ width }) as DOMRect;
  const more = m.container.querySelector<HTMLButtonElement>('[aria-haspopup=menu]')!;
  if (more) more.getBoundingClientRect = () => ({ width: 28 }) as DOMRect;
  const bar = m.list.parentElement!;
  const resize = (w: number) => {
    Object.defineProperty(bar, 'clientWidth', { configurable: true, value: w });
    for (const fn of callbacks) fn([], {} as ResizeObserver);
    flush();
  };
  const gone = () => m.tabs.map((t) => t.hasAttribute('data-overflow'));
  return { ...m, more, bar, resize, gone };
}

const eight: TabItem[] = ['One', 'Two', 'Three', 'Four', 'Five', 'Six', 'Seven', 'Eight'].map((label) => ({
  id: label.toLowerCase(),
  label,
}));

describe('TabStrip overflow: menu', () => {
  it('puts the tabs that do not fit behind "More tabs", their order kept, the selected never among them', () => {
    const value = state('two');
    const { more, resize, gone } = measured({ tabs: eight, value });
    resize(640);
    expect(gone().some(Boolean)).toBe(false);
    expect(more.hidden).toBe(true);
    // 300 - 28 = 272: three tabs of 80
    resize(300);
    expect(gone()).toEqual([false, false, false, true, true, true, true, true]);
    expect(more.hidden).toBe(false);
    expect(more.getAttribute('aria-label')).toBe('More tabs');
    // the selected one late in the row: kept, the run before it shorter
    value.set('seven');
    flush();
    expect(gone()).toEqual([false, false, true, true, true, true, false, true]);
  });

  it('the arrows skip the tabs behind the menu', () => {
    const value = state('one');
    const { tabs, resize } = measured({ tabs: eight, value });
    resize(300);
    tabs[0].focus();
    key(tabs[0], 'End');
    expect(document.activeElement).toBe(tabs[2]);
    key(tabs[2], 'ArrowRight');
    expect(document.activeElement).toBe(tabs[0]);
  });

  it('its menu lists them in order; a pick selects the tab, brought into the strip with the focus', () => {
    const value = state('one');
    const { tabs, more, resize, gone } = measured({
      tabs: eight.map((t) =>
        t.id === 'six' ? { ...t, disabled: 'Not yet' } : t.id === 'five' ? { ...t, disabled: true } : t,
      ),
      value,
      labels: { more: 'Other sections' },
    });
    resize(300);
    expect(more.getAttribute('aria-label')).toBe('Other sections');
    more.focus();
    more.click();
    const menu = document.querySelector<HTMLElement>('[role=menu]')!;
    const rows = [...menu.querySelectorAll<HTMLElement>('[role^=menuitem]')];
    expect(rows.map((r) => r.textContent?.trim())).toEqual([
      'Four',
      'Five',
      expect.stringContaining('Six'),
      'Seven',
      'Eight',
    ]);
    expect(rows[2].getAttribute('aria-disabled')).toBe('true');
    // why, never its name again; a tab that gives no reason says the strip's word
    expect([rows[1], rows[2]].map((r) => r.getAttribute('aria-description'))).toEqual(['Not available now', 'Not yet']);
    rows[3].click();
    flush();
    expect(value.value).toBe('seven');
    expect(gone()[6]).toBe(false);
    expect(document.activeElement).toBe(tabs[6]);
    expect(document.querySelector('[role=menu]')).toBeNull();
  });

  it('Escape in its menu closes it, the focus back on its button', async () => {
    const value = state('one');
    const { more, resize } = measured({ tabs: eight, value });
    resize(300);
    more.focus();
    more.click();
    expect(more.getAttribute('aria-expanded')).toBe('true');
    await Promise.resolve();
    const menu = document.querySelector<HTMLElement>('[role=menu]')!;
    expect(document.activeElement?.textContent?.trim()).toBe('Four');
    menu.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(more.getAttribute('aria-expanded')).toBe('false');
    expect(document.activeElement).toBe(more);
  });

  it('a resize while its menu holds the focus closes it, the focus back on its button', async () => {
    const value = state('one');
    const { more, resize } = measured({ tabs: eight, value });
    resize(300);
    more.click();
    await Promise.resolve();
    expect(document.activeElement?.getAttribute('role')).toBe('menuitem');
    resize(280);
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(document.activeElement).toBe(more);
  });

  it('a tab hidden or shown while its menu is open closes it (its rows would be stale), the focus back on its button', async () => {
    const value = state('one');
    const five = state(false);
    const { more, resize } = measured({
      tabs: eight.map((t) => (t.id === 'five' ? { ...t, hidden: five } : t)),
      value,
    });
    resize(300);
    more.click();
    await Promise.resolve();
    expect(document.querySelector('[role=menu]')?.textContent).toContain('Five');
    five.set(true);
    flush();
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(document.activeElement).toBe(more);
    more.click();
    expect(document.querySelector('[role=menu]')?.textContent).not.toContain('Five');
  });

  it('its icon points the other way right to left', () => {
    const remove = applyGeneratedSheet(path.join(import.meta.dirname, '../_generated/tabs.module.css.ts'));
    try {
      const value = state('one');
      const { more, container } = measured({ tabs: eight, value });
      const svg = more.querySelector('svg')!;
      expect(getComputedStyle(svg).transform).not.toBe('scaleX(-1)');
      container.setAttribute('dir', 'rtl');
      expect(getComputedStyle(svg).transform).toBe('scaleX(-1)');
    } finally {
      remove();
    }
  });

  it('a tab gone behind the menu with the focus gives it to the selected tab', () => {
    const value = state('one');
    const { tabs, resize } = measured({ tabs: eight, value });
    resize(640);
    tabs[5].focus();
    resize(300);
    expect(document.activeElement).toBe(tabs[0]);
  });

  it('a hidden tab takes no room: the tabs after it fit in its place', () => {
    const value = state('one');
    const gone3 = state(false);
    const { resize, gone } = measured({
      tabs: eight.map((t) => (t.id === 'two' ? { ...t, hidden: gone3 } : t)),
      value,
    });
    resize(300);
    expect(gone()).toEqual([false, false, false, true, true, true, true, true]);
    gone3.set(true);
    flush();
    expect(gone()).toEqual([false, false, false, false, true, true, true, true]);
  });
});

describe('TabStrip overflow: select', () => {
  it('below the width of its tabs is one select of the shown tabs; the focus follows it there and back', async () => {
    await selectLoader.load();
    const value = state('two');
    const { tabs, bar, more, resize } = measured({
      tabs: eight.map((t) => (t.id === 'three' ? { ...t, hidden: true } : t)),
      value,
      overflow: 'select',
    });
    // seven shown tabs of 80: 560
    resize(600);
    expect(bar.hasAttribute('data-narrow')).toBe(false);
    expect(more.hidden).toBe(true);
    tabs[1].focus();
    resize(500);
    expect(bar.hasAttribute('data-narrow')).toBe(true);
    await Promise.resolve();
    const button = bar.querySelector<HTMLElement>(
      '[aria-haspopup=listbox], [aria-expanded]:not([aria-haspopup=menu])',
    )!;
    expect(button.getAttribute('aria-label')).toBe('Sections');
    expect(button.textContent).toContain('Two');
    expect(document.activeElement).toBe(button);
    button.click();
    flush();
    const options = [...document.querySelectorAll<HTMLElement>('[role=option]')];
    expect(options.map((o) => o.textContent)).toEqual(['One', 'Two', 'Four', 'Five', 'Six', 'Seven', 'Eight']);
    options[4].click();
    flush();
    expect(value.value).toBe('six');
    resize(600);
    expect(bar.hasAttribute('data-narrow')).toBe(false);
    await Promise.resolve();
    expect(document.activeElement).toBe(tabs[5]);
  });

  it('with no strip name, the select has none beyond its value (never a tab’s label gone stale)', async () => {
    await selectLoader.load();
    const value = state('two');
    const { bar, resize } = measured({ tabs: eight, value, overflow: 'select', 'aria-label': undefined });
    resize(500);
    await Promise.resolve();
    const button = bar.querySelector<HTMLElement>('[aria-expanded]:not([aria-haspopup=menu])')!;
    expect(button.hasAttribute('aria-label')).toBe(false);
    expect(button.textContent).toContain('Two');
    value.set('four');
    flush();
    expect(button.textContent).toContain('Four');
  });
});
