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
import { type Child, flush, render } from '../../dom/index.js';
import { SelectionBar, type SelectionKindCount } from '../selection-bar.js';
import { DefaultStatusLabels } from '../status-line.js';
import { KeyPlatform } from '../../commands/keys.js';
import { axeViolations } from '../../testing/axe.js';
import { SelectionBench } from '../_stories/selection-bar.stories.js';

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

  it('says the app’s words in place of the count’s, whole on hover; a press focuses, ✕ clears', () => {
    const count = new State(2);
    const label = new State('2 files');
    const focus = vi.fn();
    const clear = vi.fn();
    const { host } = mount(() => <SelectionBar count={count} label={label} focus={focus} clear={clear} />);
    const words = bar(host)!.querySelector<HTMLElement>('[data-part="focus"]')!;
    expect(words.textContent).toBe('2 files');
    expect(words.getAttribute('data-tip')).toBe('2 files: Focus the selection');
    // the words cut first: their own text element (styles' ellipsis)
    expect(words.firstElementChild?.className).toMatch(/text/);
    press(words);
    expect(focus).toHaveBeenCalledTimes(1);
    press(bar(host)!.querySelector('[aria-label="Clear the selection"]'));
    expect(clear).toHaveBeenCalledTimes(1);
    label.set('');
    flush();
    expect(words.textContent).toBe('2 items');
  });

  it('without a focus the words take no press but still the pointer: their whole text on hover', () => {
    const { host } = mount(() => <SelectionBar count={new State(4)} label={new State('4 files')} clear={() => {}} />);
    const words = bar(host)!.querySelector<HTMLElement>('[data-part="focus"]')!;
    expect(words.hasAttribute('disabled')).toBe(false);
    expect(words.getAttribute('aria-disabled')).toBe('true');
    expect(words.getAttribute('data-tip')).toBe('4 files');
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

  it('⋯ asks the app for the selection’s menu under itself; none without `onMore`', () => {
    const count = new State(1);
    const more = vi.fn();
    const { host } = mount(() => <SelectionBar count={count} clear={() => {}} onMore={more} />);
    const button = bar(host)!.querySelector<HTMLElement>('[data-part="more"]')!;
    expect(button.getAttribute('aria-haspopup')).toBe('menu');
    press(button);
    expect(more).toHaveBeenCalledWith(button);
    const other = mount(() => <SelectionBar count={count} clear={() => {}} />);
    expect(bar(other.host)!.querySelector('[data-part="more"]')).toBeNull();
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
});
