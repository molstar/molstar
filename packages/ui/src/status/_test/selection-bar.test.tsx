/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { CommandItem } from '../../commands/items.js';
import type { IconName } from '../../icons.js';
import { type Child, flush, render } from '../../dom/index.js';
import { SelectionBar, type SelectionKindCount } from '../selection-bar.js';
import { DefaultStatusLabels } from '../status-line.js';
import { Icon } from '../../components/icon/icon.js';
import { KeyPlatform } from '../../commands/keys.js';
import { axeViolations } from '../../testing/axe.js';
import { applyGeneratedSheet } from '../../testing/sheet.js';
import { SelectionBench } from '../_stories/selection-bench.js';
import * as Stories from '../_stories/selection-bar.stories.js';

// The selection bar (status §2): the count in words, a press focuses, ✕ clears, Narrow to per kind, the app's actions
// with their reasons, ⋯ for the selection's menu; nothing while nothing is selected.

afterEach(() => {
  document.body.innerHTML = '';
});

function mount(child: () => Child) {
  const host = document.createElement('div');
  document.body.append(host);
  const dispose = render(child, host);
  return { host, dispose };
}

const bar = (host: HTMLElement) => host.querySelector<HTMLElement>('[data-selection-bar]');
const press = (el: Element | null | undefined) => {
  (el as HTMLElement).click();
  flush();
};

describe('SelectionBar', () => {
  it('draws nothing with nothing selected, and "N items" by plural rules once something is', () => {
    const count = new State(0);
    const { host } = mount(() => <SelectionBar count={count} clear={() => {}} />);
    expect(bar(host)).toBeNull();
    count.set(1);
    flush();
    expect(bar(host)?.getAttribute('role')).toBe('toolbar');
    expect(bar(host)?.querySelector('[data-part="focus"]')?.textContent).toBe('1 item');
    count.set(3);
    flush();
    expect(bar(host)?.querySelector('[data-part="focus"]')?.textContent).toBe('3 items');
    count.set(0);
    flush();
    expect(bar(host)).toBeNull();
    expect(DefaultStatusLabels.count(0)).toBe('0 items');
  });

  it('says the app’s words in place of the count’s, whole on hover while cut; a press focuses, ✕ clears', () => {
    const count = new State(2);
    const label = new State('2 files');
    const focus = vi.fn();
    const clear = vi.fn();
    const { host } = mount(() => <SelectionBar count={count} label={label} focus={focus} clear={clear} />);
    const words = bar(host)!.querySelector<HTMLElement>('[data-part="focus"]')!;
    expect(words.textContent).toBe('2 files');
    // its tip what a press does; the words said before it only while cut (styles §10, cut text: `cut-text.test.tsx`)
    expect(words.getAttribute('data-tip')).toBe('Focus the selection');
    expect(words.querySelector('[data-tip-part]')?.textContent).toBe('2 files');
    // the words cut first: their own text element (styles' ellipsis)
    expect(words.firstElementChild?.className).toMatch(/text/);
    press(words);
    expect(focus).toHaveBeenCalledTimes(1);
    const x = bar(host)!.querySelector('[aria-label="Clear the selection"]');
    // its glyph a dashed outline crossed out (`square-dashed-x`), never a close's `x`
    expect(x?.querySelector('svg')?.innerHTML).toBe(Icon({ name: 'square-dashed-x' }).innerHTML);
    expect(x?.querySelector('svg')?.innerHTML).not.toBe(Icon({ name: 'x' }).innerHTML);
    press(x);
    expect(clear).toHaveBeenCalledTimes(1);
    label.set('');
    flush();
    expect(words.textContent).toBe('2 items');
  });

  it('without a focus the words take no press but still the pointer: their whole text on hover while cut', () => {
    const { host } = mount(() => <SelectionBar count={new State(4)} label={new State('4 files')} clear={() => {}} />);
    const words = bar(host)!.querySelector<HTMLElement>('[data-part="focus"]')!;
    expect(words.hasAttribute('disabled')).toBe(false);
    expect(words.getAttribute('aria-disabled')).toBe('true');
    expect(words.hasAttribute('data-tip')).toBe(false);
    expect(words.hasAttribute('data-tip-overflow')).toBe(true);
    press(words);
  });

  it('a Narrow to per kind with its count, only for a mixed set', () => {
    const count = new State(3);
    const kinds = new State<readonly SelectionKindCount[]>([
      { id: 'file', label: 'files', count: 2 },
      { id: 'folder', label: 'folders', count: 1 },
    ]);
    const narrow = vi.fn();
    const { host } = mount(() => <SelectionBar count={count} clear={() => {}} kinds={kinds} narrow={narrow} />);
    const narrows = () => [...bar(host)!.querySelectorAll<HTMLElement>('[data-narrow]')];
    expect(narrows().map((b) => b.textContent)).toEqual(['Narrow to files2', 'Narrow to folders1']);
    press(narrows()[1]);
    expect(narrow).toHaveBeenCalledWith('folder');
    kinds.set([{ id: 'file', label: 'files', count: 2 }]);
    flush();
    expect(narrows()).toHaveLength(0);
  });

  it('the app’s actions: a blocked one greyed with its reason and not run; it runs once it can, in place', () => {
    const count = new State(1);
    const run = vi.fn();
    const item = (disabled?: string): CommandItem => ({
      id: 'compare',
      label: 'Compare',
      icon: 'copy',
      ...(disabled ? { disabled } : {}),
      run,
    });
    const actions = new State<readonly CommandItem[]>([item('Pick exactly two items')]);
    const { host } = mount(() => <SelectionBar count={count} clear={() => {}} actions={actions} />);
    const button = () =>
      [...bar(host)!.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent === 'Compare')!;
    const first = button();
    expect(first.getAttribute('aria-disabled')).toBe('true');
    expect(first.getAttribute('data-tip')).toBe('Pick exactly two items');
    press(first);
    expect(run).not.toHaveBeenCalled();
    actions.set([item()]);
    flush();
    // the same button (the focus stays on it), now enabled
    expect(button()).toBe(first);
    expect(first.getAttribute('aria-disabled')).toBeNull();
    press(first);
    expect(run).toHaveBeenCalledTimes(1);
    // its icon follows the item too
    const icon = () => first.querySelector('svg')?.outerHTML;
    const before = icon();
    expect(before).toBeTruthy();
    actions.set([{ ...item(), icon: 'trash-2' }]);
    flush();
    expect(button()).toBe(first);
    expect(icon()).not.toBe(before);
    actions.set([{ ...item(), icon: undefined } as CommandItem]);
    flush();
    expect(first.querySelector('svg')).toBeNull();
  });

  it('⋯ asks the app for the selection’s menu by itself, on its side, told a key’s press; none without `onMore`', () => {
    const count = new State(1);
    const more = vi.fn();
    const { host } = mount(() => <SelectionBar count={count} clear={() => {}} onMore={more} />);
    const button = bar(host)!.querySelector<HTMLElement>('[data-part="more"]')!;
    expect(button.getAttribute('aria-haspopup')).toBe('menu');
    // a pointer's click (one press): below, no row ringed
    button.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(more).toHaveBeenLastCalledWith(button, { side: 'below', keyboard: false });
    // a key's click (Enter, Space: no press count): the menu rings its first row
    button.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 0 }));
    expect(more).toHaveBeenLastCalledWith(button, { side: 'below', keyboard: true });
    const other = mount(() => <SelectionBar count={count} clear={() => {}} />);
    expect(bar(other.host)!.querySelector('[data-part="more"]')).toBeNull();
  });

  it('⋯’s menu opens above in a stage’s bottom row by default; `menuSide` decides over the slot', () => {
    const count = new State(1);
    const more = vi.fn();
    const row = document.createElement('div');
    row.setAttribute('data-msui-stage-row', '');
    document.body.append(row);
    render(() => <SelectionBar count={count} clear={() => {}} onMore={more} />, row);
    const inRow = row.querySelector<HTMLElement>('[data-part="more"]')!;
    inRow.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(more).toHaveBeenLastCalledWith(inRow, { side: 'above', keyboard: false });
    const { host } = mount(() => <SelectionBar count={count} clear={() => {}} onMore={more} menuSide="above" />);
    const own = bar(host)!.querySelector<HTMLElement>('[data-part="more"]')!;
    own.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(more).toHaveBeenLastCalledWith(own, { side: 'above', keyboard: false });
  });

  it('a toolbar: one Tab stop, ← → between its buttons (wrapping), Home and End', () => {
    const actions = new State<readonly CommandItem[]>([{ id: 'compare', label: 'Compare', run: () => {} }]);
    const { host } = mount(() => (
      <SelectionBar count={new State(2)} clear={() => {}} focus={() => {}} actions={actions} onMore={() => {}} />
    ));
    flush();
    const buttons = [...bar(host)!.querySelectorAll<HTMLElement>(':scope > button')];
    expect(buttons).toHaveLength(4);
    // one Tab stop: the first
    expect(buttons.map((b) => b.getAttribute('tabindex'))).toEqual(['0', '-1', '-1', '-1']);
    const key = (k: string) => {
      document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));
      flush();
    };
    buttons[0].focus();
    key('ArrowRight');
    expect(document.activeElement).toBe(buttons[1]);
    expect(buttons.map((b) => b.getAttribute('tabindex'))).toEqual(['-1', '0', '-1', '-1']);
    key('End');
    expect(document.activeElement).toBe(buttons[3]);
    key('ArrowRight');
    expect(document.activeElement).toBe(buttons[0]);
    key('ArrowLeft');
    expect(document.activeElement).toBe(buttons[3]);
    key('Home');
    expect(document.activeElement).toBe(buttons[0]);
  });

  it('a press that removes its own button gives the focus to the next, else the previous, never the body', async () => {
    const settle = async () => {
      flush();
      await Promise.resolve();
      await Promise.resolve();
      flush();
    };
    const kinds = new State<readonly SelectionKindCount[]>([
      { id: 'file', label: 'files', count: 2 },
      { id: 'folder', label: 'folders', count: 1 },
    ]);
    const act = (id: string): CommandItem => ({ id, label: id, run: () => {} });
    const actions = new State<readonly CommandItem[]>([act('Color'), act('Hide')]);
    const { host } = mount(() => (
      <SelectionBar
        count={new State(3)}
        clear={() => {}}
        kinds={kinds}
        narrow={() => kinds.set([{ id: 'folder', label: 'folders', count: 1 }])}
        actions={actions}
      />
    ));
    flush();
    const named = (t: string) =>
      [...bar(host)!.querySelectorAll<HTMLElement>(':scope > button')].find((b) => b.textContent === t);
    // Narrow to folders leaves one kind: both Narrow to buttons go, the focus to the next button (Color)
    const folders = bar(host)!.querySelector<HTMLElement>('[data-narrow="folder"]')!;
    folders.focus();
    folders.click();
    await settle();
    expect(bar(host)!.querySelector('[data-narrow]')).toBeNull();
    expect(document.activeElement).toBe(named('Color'));
    // the last action goes: the previous takes the focus
    named('Hide')!.focus();
    actions.set([act('Color')]);
    await settle();
    expect(document.activeElement).toBe(named('Color'));
  });

  it('the bar gone with the focus (its ✕): the app’s place takes it; its Tab stop kept for when it shows again', async () => {
    const count = new State(2);
    const list = document.createElement('button');
    document.body.append(list);
    const { host } = mount(() => (
      <SelectionBar count={count} clear={() => count.set(0)} onMore={() => {}} returnFocus={() => list} />
    ));
    flush();
    const buttons = () => [...bar(host)!.querySelectorAll<HTMLElement>(':scope > button')];
    // the Tab stop on ⋯, then hidden and shown: still on ⋯
    buttons()[2].focus();
    list.focus();
    count.set(0);
    flush();
    count.set(1);
    flush();
    expect(buttons().map((b) => b.getAttribute('tabindex'))).toEqual(['-1', '-1', '0']);
    // ✕ pressed with the focus on it: the bar goes, the focus to the app's place
    const x = buttons()[1];
    x.focus();
    x.click();
    flush();
    await Promise.resolve();
    expect(bar(host)).toBeNull();
    expect(document.activeElement).toBe(list);
  });

  it('an action’s sentence is its accessible description (its reason while blocked, else its hint), the tip kept', () => {
    const item = (disabled?: string): CommandItem => ({
      id: 'color',
      label: 'Color',
      hint: 'Color the 2 items; leaves the rest',
      ...(disabled ? { disabled } : {}),
      run: () => {},
    });
    const actions = new State<readonly CommandItem[]>([item()]);
    const { host } = mount(() => <SelectionBar count={new State(2)} clear={() => {}} actions={actions} />);
    const button = [...bar(host)!.querySelectorAll<HTMLElement>('button')].find((b) => b.textContent === 'Color')!;
    expect(button.getAttribute('aria-description')).toBe('Color the 2 items; leaves the rest');
    expect(button.getAttribute('data-tip')).toBe('Color the 2 items; leaves the rest');
    actions.set([item('Nothing to color')]);
    flush();
    expect(button.getAttribute('aria-description')).toBe('Nothing to color');
    expect(button.getAttribute('data-tip')).toBe('Nothing to color');
  });

  it('one line: the bar never wraps; its words shrink first, then a Narrow to, which clips its count', () => {
    const css = readFileSync(path.resolve(import.meta.dirname, '../selection-bar.module.css'), 'utf8');
    // a selector's own rule (the last: a shared one comes first)
    const rule = (sel: string) =>
      [...css.matchAll(new RegExp(`\\n${sel.replace('.', '\\.')} \\{([^}]*)\\}`, 'g'))].pop()?.[1] ?? '';
    expect(rule('.bar')).toMatch(/flex-wrap: nowrap/);
    expect(rule('.bar')).toMatch(/overflow: clip/);
    // the words shrink first, a Narrow to next: the words' shrink far above its
    const shrink = (sel: string) => Number(rule(sel).match(/flex: 0 (\d+) auto/)?.[1] ?? 0);
    expect(shrink('.words')).toBeGreaterThanOrEqual(100 * shrink('.narrow'));
    expect(shrink('.narrow')).toBeGreaterThan(0);
    // each clips what it holds: a shrunk Narrow to's count never draws over the next button
    expect(rule('.words')).toMatch(/overflow: clip/);
    expect(rule('.narrow')).toMatch(/overflow: clip/);
    expect(rule('.count')).toMatch(/flex: none/);
    expect(rule('.more')).toMatch(/flex: none/);
    expect(rule('.text')).toMatch(/text-overflow: ellipsis/);
  });

  it('no axe violation', async () => {
    const { host } = mount(() => (
      <SelectionBar count={new State(2)} clear={() => {}} focus={() => {}} onMore={() => {}} />
    ));
    expect(await axeViolations(host)).toBe('');
  });

  it('the story: picks through the list’s grammar, the actions through the manager’s keymap', async () => {
    const mac = KeyPlatform.mac;
    KeyPlatform.mac = false;
    try {
      const { host } = mount(() => <SelectionBench words narrow />);
      const bench = host.firstElementChild as HTMLElement;
      const key = (k: string, init: KeyboardEventInit = {}) => {
        bench.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init }));
        flush();
      };
      const words = () => bar(host)?.querySelector('[data-part="focus"]')?.textContent;
      expect(words()).toBe('2 files');
      // two picked: Compare runs on Alt+C (the keymap's)
      key('c', { altKey: true, code: 'KeyC' });
      await Promise.resolve();
      flush();
      expect(host.textContent).toContain('Compare: README.md, notes.txt');
      // Ctrl+A (the list's grammar): a mixed set, Narrow to per kind
      key('a', { ctrlKey: true, code: 'KeyA' });
      expect(words()).toBe('6 selected: 4 files, 2 folders');
      expect([...bar(host)!.querySelectorAll('[data-narrow]')].map((b) => b.textContent)).toEqual([
        'Narrow to files4',
        'Narrow to folders2',
      ]);
      press(bar(host)!.querySelector('[data-narrow="folder"]'));
      expect(words()).toBe('2 folders');
      // Escape clears: no bar
      key('Escape');
      expect(bar(host)).toBeNull();
    } finally {
      KeyPlatform.mac = mac;
    }
  });

  it('one line short of room: the actions drop their words first (icon only), the words with the count stay whole; with room again they come back', async () => {
    // a ResizeObserver told by hand (jsdom has none): `grow(box)` tells the observers of that box only
    const observed = new Map<Element, (() => void)[]>();
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(private fn: () => void) {}
        observe(el: Element) {
          observed.set(el, [...(observed.get(el) ?? []), this.fn]);
        }
        unobserve() {}
        disconnect() {}
      },
    );
    const act = (id: string, label: string, icon?: 'palette' | 'eye-off'): CommandItem => ({
      id,
      label,
      ...(icon ? { icon } : {}),
      hint: `${label} the selection`,
      run: () => {},
    });
    const actions = new State<readonly CommandItem[]>([
      act('color', 'Color', 'palette'),
      act('hide', 'Hide', 'eye-off'),
      act('apply', 'Apply'),
    ]);
    // a stage's layout: a container whose width changes, a slot inside it sized to its content (a stage's row), the bar
    const container = document.createElement('div');
    const slot = document.createElement('div');
    container.append(slot);
    document.body.append(container);
    render(
      () => (
        <SelectionBar
          count={new State(49)}
          label={new State('49 files')}
          clear={() => {}}
          actions={actions}
          onMore={() => {}}
        />
      ),
      slot,
    );
    flush();
    const el = bar(slot)!;
    // laid out by hand: 8 px a character plus 16, an icon button 24; the words shrink, nothing else does; the slot as
    // wide as the bar wants, at most the container
    let room = 300;
    const compact = () => el.hasAttribute('data-compact');
    const button = (b: HTMLElement) => {
      const words = b.textContent ?? '';
      if (b.dataset.part === 'focus') return 0;
      if (b.dataset.part === 'more' || !words) return 24;
      return compact() && b.hasAttribute('data-has-icon') ? 24 : 24 + 8 * words.length;
    };
    const text = el.querySelector<HTMLElement>('[data-part="focus"] span')!;
    const natural = () => 16 + 8 * text.textContent!.length;
    const fixed = () => [...el.querySelectorAll<HTMLElement>(':scope > button')].reduce((w, b) => w + button(b), 0);
    const width = () => Math.min(room, fixed() + natural());
    let slotWas = width();
    Object.defineProperty(el, 'clientWidth', { configurable: true, get: width });
    Object.defineProperty(el, 'scrollWidth', { configurable: true, get: () => Math.max(width(), fixed()) });
    Object.defineProperty(text, 'scrollWidth', { configurable: true, get: natural });
    Object.defineProperty(text, 'clientWidth', {
      configurable: true,
      get: () => Math.min(natural(), Math.max(0, width() - fixed())),
    });
    /** The container's width changes: its observers told, and the slot's when its own width changed. */
    const resize = async (to: number) => {
      room = to;
      for (const fn of observed.get(container) ?? []) fn();
      if (width() !== slotWas) for (const fn of observed.get(slot) ?? []) fn();
      // the re-fit waits for the page's frame
      await new Promise((r) => setTimeout(r, 40));
      flush();
      slotWas = width();
    };
    await Promise.resolve();
    await Promise.resolve();
    flush();
    // the old order cut the words here ("49 fi…": 80 px wanted, 68 left beside the actions' words)
    expect(compact()).toBe(true);
    expect(text.scrollWidth).toBeLessThanOrEqual(text.clientWidth);
    slotWas = width();
    const named = (n: string) => el.querySelector<HTMLElement>(`button[aria-label="${n}"]`)!;
    // icon only: the label kept as its name and its tip; an action without an icon keeps its words
    expect(named('Color').hasAttribute('data-has-icon')).toBe(true);
    expect(named('Color').getAttribute('data-tip')).toBe('Color');
    expect(named('Hide').getAttribute('data-tip')).toBe('Hide');
    expect(named('Apply').hasAttribute('data-has-icon')).toBe(false);
    // the container wider: the slot (sized to the bar) does not change, the room above it does: the words come back
    await resize(500);
    expect(compact()).toBe(false);
    expect(named('Color').getAttribute('data-tip')).toBe('Color the selection');
    // the words would cut even icon only: still icon only, the words cut by their flex
    await resize(140);
    expect(compact()).toBe(true);
    expect(text.scrollWidth).toBeGreaterThan(text.clientWidth);
  });

  it("icon only hides an action's words by its own rule, the ✕ and ⋯ never shrink", () => {
    const remove = applyGeneratedSheet(path.resolve(import.meta.dirname, '../_generated/selection-bar.module.css.ts'));
    try {
      const act = (id: string, label: string, icon?: IconName): CommandItem => ({
        id,
        label,
        ...(icon ? { icon } : {}),
        run: () => {},
      });
      const { host } = mount(() => (
        <SelectionBar
          count={new State(2)}
          clear={() => {}}
          actions={new State<readonly CommandItem[]>([act('color', 'Color', 'palette'), act('apply', 'Apply')])}
          onMore={() => {}}
        />
      ));
      const el = bar(host)!;
      const words = (name: string) => el.querySelector<HTMLElement>(`button[aria-label="${name}"] [class*="label"]`)!;
      const display = (name: string) => getComputedStyle(words(name)).display;
      expect(display('Color')).not.toBe('none');
      el.setAttribute('data-compact', '');
      // the bar short of room: an action with an icon shows only it, one without keeps its words
      expect(display('Color')).toBe('none');
      expect(display('Apply')).not.toBe('none');
      // the ✕ and ⋯ keep their size while the words shrink
      for (const button of [
        el.querySelector<HTMLElement>('[aria-label="Clear the selection"]')!,
        el.querySelector<HTMLElement>('[data-part="more"]')!,
      ]) {
        expect(button).not.toBeNull();
        expect(getComputedStyle(button).flexShrink).toBe('0');
      }
    } finally {
      remove();
    }
  });

  // a story's hint promises only what it binds
  describe('the stories bind what their hints say', () => {
    /** A story drawn into the page (its root renders once connected). */
    const draw = async (name: keyof typeof Stories) => {
      const el = (Stories[name] as { render: () => HTMLElement }).render();
      document.body.append(el);
      await Promise.resolve();
      flush();
      return el;
    };

    it('Default: the bar’s ✕ by keyboard gives the focus back to the list', async () => {
      const el = await draw('Default');
      const x = el.querySelector<HTMLElement>('[data-selection-bar] [aria-label="Clear the selection"]')!;
      // the first of the theme pair: its bar's ✕ and its list
      const list = el.querySelector('[role=listbox]');
      x.focus();
      x.click();
      flush();
      await Promise.resolve();
      expect(document.activeElement).toBe(list);
    });

    it('Mixed kinds: starts where its hint says (2 files, 2 folders), a Narrow to per kind', async () => {
      const el = await draw('MixedKinds');
      const first = el.querySelector('[data-selection-bar]')!;
      expect(first.querySelector('[data-part="focus"]')?.textContent).toBe('4 selected: 2 files, 2 folders');
      expect([...first.querySelectorAll('[data-narrow]')].map((b) => b.getAttribute('data-narrow'))).toEqual([
        'file',
        'folder',
      ]);
      expect(el.textContent).toContain('4 selected: 2 files, 2 folders');
    });

    it('Narrow: ⋯ opens the selection’s menu', async () => {
      const el = await draw('Narrow');
      const more = el.querySelector<HTMLElement>('[aria-label="More for the selection"]')!;
      more.click();
      flush();
      expect(document.querySelector('[role=menu]')).not.toBeNull();
      document
        .querySelector('[role=menu]')!
        .dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    });
  });
});
