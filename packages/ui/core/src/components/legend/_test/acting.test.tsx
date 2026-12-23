/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { createRoot, flush, render } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import { installMenuPress, openMenu } from '../../context-menu/context-menu.js';
import { classes } from '../_generated/legend.module.css.js';
import { Legend, type LegendItem, type LegendMenuOpen, type LegendProps } from '../legend.js';
import { applyLegendSheet } from './sheet.js';

// A legend that acts (legend §1): an eye per entry, the label a button that selects, a ⋯ and a right-click for the
// entry's menu, a header under the title; the entries one Tab stop with their keys; entries changing under an open menu
// close it, the focus to the entry in its place.

let pressDispose: (() => void) | undefined;
afterEach(() => {
  pressDispose?.();
  pressDispose = undefined;
  for (const m of document.querySelectorAll('[role=menu]'))
    m.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

const Items: LegendItem[] = [
  { id: 'a', label: 'Alpha', color: '#e1405f' },
  { id: 'b', label: 'Beta', color: '#f2b53a' },
  { id: 'c', label: 'Gamma', color: null },
];

function mount(extra: Partial<LegendProps> = {}) {
  const shown = new State<ReadonlySet<string>>(new Set(['a', 'b', 'c']));
  const selected = new State<string | undefined>(undefined);
  const toggle = vi.fn((id: string) => {
    const next = new Set(shown.value);
    if (next.has(id)) next.delete(id);
    else next.add(id);
    shown.set(next);
  });
  const select = vi.fn((id: string) => selected.set(id));
  const menu = vi.fn<(id: string, anchor: HTMLElement, open: LegendMenuOpen) => (() => void) | undefined>(
    () => undefined,
  );
  const host = document.createElement('div');
  document.body.append(host);
  render(
    () => (
      <Legend
        title="Kinds"
        items={Items}
        shown={shown}
        toggle={toggle}
        selected={selected}
        select={select}
        menu={menu}
        {...extra}
      />
    ),
    host,
  );
  const legend = host.querySelector<HTMLElement>('[aria-label="Legend"]')!;
  const entries = () => [...legend.querySelectorAll<HTMLElement>('[data-legend-entry]')];
  const entry = (label: string) => entries().find((e) => e.getAttribute('aria-label') === label)!;
  const eye = (label: string) => entry(label).querySelector<HTMLButtonElement>('button[aria-label^="Visibility of "]')!;
  return { host, legend, entries, entry, eye, shown, selected, toggle, select, menu };
}

const key = (el: Element, k: string, init: KeyboardEventInit = {}) =>
  el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init }));

describe('Legend, an entry that acts', () => {
  it('an eye per entry at its end: a toggle of one name, pressed while shown, the app’s toggle', () => {
    const t = mount();
    const eye = t.eye('Beta');
    expect(eye.getAttribute('aria-label')).toBe('Visibility of Beta');
    expect(eye.getAttribute('aria-pressed')).toBe('true');
    // drawn as an eye: the press look on the hidden one (styles §10, the eye's column)
    expect(eye.hasAttribute('data-eye')).toBe(true);
    expect(eye.hasAttribute('data-row-state')).toBe(false);
    expect(t.entry('Beta').lastElementChild).toBe(eye);
    eye.click();
    flush();
    expect(t.toggle).toHaveBeenCalledWith('b');
    // the name the same, `aria-pressed` the state
    expect(eye.getAttribute('aria-label')).toBe('Visibility of Beta');
    expect(eye.getAttribute('aria-pressed')).toBe('false');
    // a hidden entry's eye is a state of the entry: it shows while idle
    expect(eye.hasAttribute('data-row-state')).toBe(true);
  });

  it('a hidden entry’s mark and label in the muted ink, over the selected one’s accent; a shown one’s in its own', () => {
    const t = mount();
    const remove = applyLegendSheet();
    try {
      const parts = (label: string) => {
        const e = t.entry(label);
        const mark = e.querySelector<HTMLElement>(`.${classes.mark}`)!;
        return {
          label: getComputedStyle(e.querySelector<HTMLElement>(`.${classes.label}`)!).color,
          slot: getComputedStyle(mark.parentElement!).color,
          mark: getComputedStyle(mark).getPropertyValue('--msui-legend-color').trim(),
        };
      };
      const muted = 'var(--msui-text-muted)';
      t.selected.set('b');
      flush();
      expect(parts('Beta').label).not.toBe(muted);
      expect(parts('Beta').mark).not.toBe(muted);
      t.eye('Beta').click();
      flush();
      expect(t.entry('Beta').hasAttribute('data-legend-hidden')).toBe(true);
      expect(parts('Beta')).toEqual({ label: muted, slot: muted, mark: muted });
      // the shown entries keep their ink and their color (on the slot, the mark's by inheritance)
      expect(parts('Alpha').label).not.toBe(muted);
      expect(
        t.entry('Alpha').querySelector<HTMLElement>(`.${classes.slot}`)!.style.getPropertyValue('--msui-legend-color'),
      ).toBe('#e1405f');
      t.eye('Beta').click();
      flush();
      expect(t.entry('Beta').hasAttribute('data-legend-hidden')).toBe(false);
      expect(parts('Beta').label).not.toBe(muted);
    } finally {
      remove();
    }
  });

  it('the label a button that selects; the selected entry is current', () => {
    const t = mount();
    const label = t.entry('Gamma').querySelector<HTMLButtonElement>('button:not([aria-label])')!;
    expect(label.textContent).toBe('Gamma');
    label.click();
    flush();
    expect(t.select).toHaveBeenCalledWith('c');
    expect(t.entries().map((e) => e.getAttribute('aria-current'))).toEqual([null, null, 'true']);
  });

  it('a ⋯ per entry and its right-click open the app’s menu on an anchor', () => {
    const t = mount();
    const more = t.entry('Alpha').querySelector<HTMLButtonElement>('button[aria-haspopup="menu"]')!;
    expect(more.getAttribute('aria-label')).toBe('More for Alpha');
    more.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(t.menu).toHaveBeenLastCalledWith('a', more, expect.objectContaining({ keyboard: false }));
    // a key's click on ⋯ is the keyboard's
    more.click();
    expect(t.menu.mock.lastCall![2].keyboard).toBe(true);
    const right = new MouseEvent('contextmenu', { bubbles: true, cancelable: true });
    t.entry('Beta').dispatchEvent(right);
    expect(right.defaultPrevented).toBe(true);
    expect(t.menu).toHaveBeenLastCalledWith('b', t.entry('Beta'), expect.objectContaining({ keyboard: false }));
    // the ⋯'s click never selects
    expect(t.select).not.toHaveBeenCalled();
  });

  it('a header under the title, folded with the entries', () => {
    const t = mount({ header: <span data-q="">Colored by kind</span> });
    const header = t.legend.querySelector<HTMLElement>('[data-q]')!.parentElement!;
    expect(header.previousElementSibling?.tagName).toBe('BUTTON');
    expect(header.hidden).toBe(false);
    (header.previousElementSibling as HTMLButtonElement).click();
    flush();
    expect(header.hidden).toBe(true);
    expect(t.entries()).toHaveLength(0);
  });

  it('the entries are one Tab stop: ↑ ↓ move, Enter selects, Space shows or hides, the menu key and Shift+F10 open the menu', () => {
    const t = mount();
    flush();
    expect(t.entries().map((e) => e.tabIndex)).toEqual([0, -1, -1]);
    // their controls are out of the Tab order: the entry's keys reach what they do
    for (const b of t.legend.querySelectorAll<HTMLElement>('[data-legend-entry] button')) expect(b.tabIndex).toBe(-1);
    t.entries()[0].focus();
    key(t.entries()[0], 'ArrowDown');
    expect(document.activeElement).toBe(t.entry('Beta'));
    key(document.activeElement!, 'Enter');
    flush();
    expect(t.select).toHaveBeenLastCalledWith('b');
    const space = new KeyboardEvent('keydown', { key: ' ', bubbles: true, cancelable: true });
    document.activeElement!.dispatchEvent(space);
    flush();
    expect(space.defaultPrevented).toBe(true);
    expect(t.toggle).toHaveBeenLastCalledWith('b');
    expect(t.eye('Beta').getAttribute('aria-pressed')).toBe('false');
    key(document.activeElement!, 'F10', { shiftKey: true });
    expect(t.menu).toHaveBeenLastCalledWith('b', t.entry('Beta'), expect.objectContaining({ keyboard: true }));
    key(document.activeElement!, 'ContextMenu');
    expect(t.menu).toHaveBeenCalledTimes(2);
    key(document.activeElement!, 'ArrowUp');
    expect(document.activeElement).toBe(t.entry('Alpha'));
    // ↑ stops at the first entry (a list's ends)
    key(document.activeElement!, 'ArrowUp');
    expect(document.activeElement).toBe(t.entry('Alpha'));
  });

  it('the keys are the entry’s wherever the focus is in it (a control focused by a press)', () => {
    const t = mount();
    flush();
    const label = t.entry('Beta').querySelector<HTMLButtonElement>('button:not([aria-label])')!;
    label.focus();
    expect(document.activeElement).toBe(t.entry('Beta'));
    const space = new KeyboardEvent('keydown', { key: ' ', bubbles: true, cancelable: true });
    document.activeElement!.dispatchEvent(space);
    flush();
    expect(t.toggle).toHaveBeenLastCalledWith('b');
    expect(t.select).not.toHaveBeenCalled();
    key(document.activeElement!, 'F10', { shiftKey: true });
    expect(t.menu).toHaveBeenLastCalledWith('b', t.entry('Beta'), expect.objectContaining({ keyboard: true }));
    t.eye('Alpha').focus();
    key(document.activeElement!, 'ArrowDown');
    expect(document.activeElement).toBe(t.entry('Beta'));
    key(document.activeElement!, 'Enter');
    flush();
    expect(t.select).toHaveBeenLastCalledWith('b');
  });

  it('has no axe violations', async () => {
    const t = mount({ header: <span>Colored by kind</span> });
    t.selected.set('a');
    flush();
    expect(await axeViolations(t.host)).toBe('');
  });
});

describe('Legend, entries changing under an open menu', () => {
  function withMenu() {
    const items = new State<readonly LegendItem[]>(Items);
    const closed = vi.fn();
    const t = mount({
      items,
      menu: (id, anchor, open) =>
        openMenu({ below: anchor }, [{ id: 'rename', label: `Rename ${id}`, run() {} }], {
          root: document.body,
          onClose: () => {
            closed();
            open.onClose();
          },
        }),
    });
    return { ...t, items, closed };
  }

  it('closes the menu, the focus to the entry now in the removed one’s place (read after a keyboard press)', async () => {
    const t = withMenu();
    flush();
    t.entry('Beta').focus();
    key(t.entry('Beta'), 'ContextMenu');
    expect(document.querySelector('[role=menu]')).not.toBeNull();
    expect(t.legend.contains(document.activeElement)).toBe(false);
    t.items.set([Items[0], Items[2]]);
    flush();
    await Promise.resolve();
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(t.closed).toHaveBeenCalledTimes(1);
    expect(document.activeElement).toBe(t.entry('Gamma'));
  });

  it('the same entry keeps the focus when it stays; the last when its place is gone; the title when none is left', async () => {
    const t = withMenu();
    flush();
    t.entry('Gamma').focus();
    key(t.entry('Gamma'), 'F10', { shiftKey: true });
    t.items.set([{ id: 'z', label: 'Zeta', color: '#000' }, ...Items]);
    flush();
    await Promise.resolve();
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(document.activeElement?.getAttribute('aria-label')).toBe('Gamma');

    key(document.activeElement!, 'ContextMenu');
    t.items.set(Items.slice(0, 1));
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(t.entry('Alpha'));

    key(document.activeElement!, 'ContextMenu');
    t.items.set([]);
    flush();
    await Promise.resolve();
    expect(document.activeElement?.textContent).toBe('Kinds');
  });

  it('the same entry (its object replaced: its element drawn again) takes the focus the menu could not give back', async () => {
    const t = withMenu();
    flush();
    const before = t.entry('Beta');
    before.focus();
    key(before, 'ContextMenu');
    // replaced and moved first: found by its id, not its old place
    t.items.set([{ ...Items[1] }, Items[0], Items[2]]);
    flush();
    await Promise.resolve();
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(before.isConnected).toBe(false);
    expect(document.activeElement).toBe(t.entry('Beta'));
    expect(document.activeElement).not.toBe(before);
  });

  it('a menu that leaves the focus in the legend is closed too, the focus left where the arrows put it', async () => {
    const items = new State<readonly LegendItem[]>(Items);
    const close = vi.fn();
    const t = mount({ items, menu: () => close });
    flush();
    t.entry('Alpha').focus();
    key(t.entry('Alpha'), 'ContextMenu');
    key(t.entry('Alpha'), 'ArrowDown');
    expect(document.activeElement).toBe(t.entry('Beta'));
    items.set(Items.slice(1));
    flush();
    await Promise.resolve();
    expect(close).toHaveBeenCalledTimes(1);
    expect(document.activeElement).toBe(t.entry('Beta'));
  });

  it('a menu closed before the entries change leaves the focus where it is', async () => {
    const t = withMenu();
    flush();
    const outside = document.createElement('button');
    document.body.append(outside);
    t.entry('Beta').focus();
    key(t.entry('Beta'), 'ContextMenu');
    document
      .querySelector('[role=menu]')!
      .dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    outside.focus();
    t.items.set(Items.slice(1));
    flush();
    await Promise.resolve();
    expect(document.activeElement).toBe(outside);
  });
});

describe('Legend, a press on ⋯', () => {
  it('opens the menu as the pointer’s (installMenuPress runs the click at once, its detail 0)', () => {
    const menu = vi.fn<(id: string, anchor: HTMLElement, open: LegendMenuOpen) => (() => void) | undefined>(
      () => undefined,
    );
    const host = document.createElement('div');
    document.body.append(host);
    createRoot((d) => {
      pressDispose = d;
      installMenuPress(host);
      render(() => <Legend items={Items} menu={menu} />, host);
    });
    const more = host.querySelector<HTMLButtonElement>('button[aria-haspopup="menu"]')!;
    more.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true, button: 0 }));
    expect(menu).toHaveBeenCalledTimes(1);
    expect(menu.mock.lastCall![2].keyboard).toBe(false);
    window.dispatchEvent(new PointerEvent('pointerup'));
  });
});

describe('Legend, ids', () => {
  it('ids are unique within an acting legend: entries sharing one (a label repeated, no id) are said once', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const items = new State<readonly LegendItem[]>([
      { label: 'Same', color: '#000' },
      { label: 'Same', color: '#fff' },
    ]);
    mount({ items });
    expect(warn).toHaveBeenCalledTimes(1);
    expect(warn.mock.calls[0][1]).toBe('Same');
    items.set([...items.value, { label: 'Same', color: '#888' }]);
    flush();
    expect(warn).toHaveBeenCalledTimes(1);
    // distinct ids, or a plain key, say nothing
    warn.mockClear();
    mount({
      items: [
        { id: 'x', label: 'Same', color: '#000' },
        { id: 'y', label: 'Same', color: '#fff' },
      ],
    });
    const host = document.createElement('div');
    document.body.append(host);
    render(() => <Legend items={items} />, host);
    expect(warn).not.toHaveBeenCalled();
  });
});
