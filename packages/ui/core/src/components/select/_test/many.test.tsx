/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { KeyPlatform } from '../../../commands/keys.js';
import { flush, render } from '../../../dom/index.js';
import type { SelectionPort } from '../../../selection/list-selection.js';
import { state } from '../../../state.js';
import { OptionList, type SelectOption } from '../select.js';

// An option list of many (styles §10, selection §1): members drawn and picked through the grammar, the list open;
// Escape closes the list and keeps the selection (the layer's dismissal first: keys K2, shell §4).

const options: SelectOption[] = [
  ['a', 'Alpha'],
  ['b', 'Beta'],
  ['c', 'Gamma', 'Greek'],
  ['d', 'Delta', 'Greek'],
];
let mac: boolean;

beforeEach(() => {
  mac = KeyPlatform.mac;
  KeyPlatform.mac = false;
});

afterEach(() => {
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

function mount(members: string[] = []) {
  const selected = state<ReadonlySet<string>>(new Set(members));
  const selection: SelectionPort<string> = {
    value: selected,
    set: (keys) => selected.set(new Set(keys)),
    clear: () => selected.set(new Set()),
  };
  const close = vi.fn();
  const container = document.createElement('div');
  document.body.append(container);
  const dispose = render(
    () => <OptionList options={options} selection={selection} onClose={close} aria-label="Letters" />,
    container,
  );
  flush();
  const listbox = container.querySelector<HTMLElement>('[role="listbox"]')!;
  const option = (label: string) =>
    [...container.querySelectorAll<HTMLElement>('[role="option"]')].find((o) => o.textContent === label)!;
  const lit = () =>
    [...container.querySelectorAll<HTMLElement>('[role="option"][aria-selected="true"]')].map((o) => o.textContent);
  const click = (label: string, init: MouseEventInit = {}) => {
    option(label).dispatchEvent(new MouseEvent('click', { bubbles: true, ...init }));
    flush();
  };
  const key = (init: KeyboardEventInit) => {
    const e = new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init });
    option('Alpha').dispatchEvent(e);
    flush();
    return e;
  };
  return { container, selected, listbox, option, lit, click, key, close, dispose };
}

describe('OptionList of many', () => {
  it('is multiselectable; each option says whether it is a member; a press goes through the grammar, open', () => {
    const t = mount(['b']);
    expect(t.listbox.getAttribute('aria-multiselectable')).toBe('true');
    expect(t.lit()).toEqual(['Beta']);
    t.click('Alpha', { ctrlKey: true });
    expect(t.lit()).toEqual(['Alpha', 'Beta']);
    t.click('Alpha');
    expect(t.lit()).toEqual(['Alpha']);
    t.click('Beta', { shiftKey: true });
    expect(t.lit()).toEqual(['Alpha', 'Beta']);
    expect(t.close).not.toHaveBeenCalled();
    t.dispose();
  });

  it('Mod+A selects every option; Escape closes the list and keeps the members', () => {
    const t = mount();
    t.key({ key: 'a', ctrlKey: true });
    // the shown options (Greek is closed)
    expect([...t.selected.value]).toEqual(['a', 'b']);
    // no claim on the layers' Escape (dismiss.ts)
    expect(t.listbox.closest('[data-msui-escape]')).toBeNull();
    expect(t.key({ key: 'Escape' }).defaultPrevented).toBe(true);
    expect(t.close).toHaveBeenCalledTimes(1);
    expect(t.selected.value.size).toBe(2);
    t.dispose();
  });

  it('a long list: Escape in its empty search field closes it, the members kept', () => {
    const long: SelectOption[] = Array.from({ length: 14 }, (_, i) => [`o${i}`, `Option ${i}`]);
    const selected = state<ReadonlySet<string>>(new Set(['o1', 'o2']));
    const selection: SelectionPort<string> = {
      value: selected,
      set: (keys) => selected.set(new Set(keys)),
      clear: () => selected.set(new Set()),
    };
    const close = vi.fn();
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => <OptionList options={long} selection={selection} onClose={close} aria-label="Many" />,
      container,
    );
    flush();
    const field = container.querySelector<HTMLInputElement>('input')!;
    field.focus();
    field.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    flush();
    expect(close).toHaveBeenCalledTimes(1);
    expect([...selected.value]).toEqual(['o1', 'o2']);
    dispose();
  });

  it('ranges and Mod+A take the options as shown: a closed group’s are not', () => {
    const t = mount();
    // Greek (Gamma, Delta) is closed: no member of it is current
    t.click('Alpha');
    t.click('Beta', { shiftKey: true });
    expect([...t.selected.value]).toEqual(['a', 'b']);
    t.key({ key: 'a', ctrlKey: true });
    expect([...t.selected.value]).toEqual(['a', 'b']);
    t.dispose();
  });

  it('ranges take a search’s matches only', () => {
    const long: SelectOption[] = Array.from({ length: 14 }, (_, i) => [`o${i}`, `Option ${i}`]);
    const selected = state<ReadonlySet<string>>(new Set());
    const selection: SelectionPort<string> = {
      value: selected,
      set: (keys) => selected.set(new Set(keys)),
      clear: () => selected.set(new Set()),
    };
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => <OptionList options={long} selection={selection} onClose={() => {}} aria-label="Many" />,
      container,
    );
    flush();
    const field = container.querySelector<HTMLInputElement>('input')!;
    field.value = 'Option 1';
    field.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    const option = (label: string) =>
      [...container.querySelectorAll<HTMLElement>('[role="option"]')].find((o) => o.textContent === label)!;
    option('Option 1').dispatchEvent(new MouseEvent('click', { bubbles: true }));
    option('Option 12').dispatchEvent(new MouseEvent('click', { bubbles: true, shiftKey: true }));
    flush();
    expect([...selected.value]).toEqual(['o1', 'o10', 'o11', 'o12']);
    dispose();
  });

  it('Enter in the search field toggles the first match, keeping the other members', () => {
    const long: SelectOption[] = Array.from({ length: 14 }, (_, i) => [`o${i}`, `Option ${i}`]);
    const selected = state<ReadonlySet<string>>(new Set(['o2']));
    const selection: SelectionPort<string> = {
      value: selected,
      set: (keys) => selected.set(new Set(keys)),
      clear: () => selected.set(new Set()),
    };
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => <OptionList options={long} selection={selection} onClose={() => {}} aria-label="Many" />,
      container,
    );
    flush();
    const field = container.querySelector<HTMLInputElement>('input')!;
    field.value = 'Option 5';
    field.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    const enter = () => {
      field.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
      flush();
    };
    enter();
    expect([...selected.value]).toEqual(['o2', 'o5']);
    enter();
    expect([...selected.value]).toEqual(['o2']);
    dispose();
  });

  it('a run of members as shown is one block (data-block): a group’s head splits it, a search’s misses join it', () => {
    const t = mount(['a', 'b']);
    const block = (label: string) => t.option(label).getAttribute('data-block');
    expect([block('Alpha'), block('Beta')]).toEqual(['first', 'last']);
    // Beta, then Greek's head, then Gamma (open): not one run
    t.selected.set(new Set(['b', 'c']));
    t.container.querySelector<HTMLElement>('[data-group-head]')!.click();
    flush();
    expect([block('Beta'), block('Gamma')]).toEqual([null, null]);
    t.dispose();
    const long: SelectOption[] = Array.from({ length: 14 }, (_, i) => [`o${i}`, `Option ${i}`]);
    const selected = state<ReadonlySet<string>>(new Set(['o1', 'o10']));
    const port: SelectionPort<string> = {
      value: selected,
      set: (keys) => selected.set(new Set(keys)),
      clear: () => selected.set(new Set()),
    };
    const box = document.createElement('div');
    document.body.append(box);
    const dispose = render(() => <OptionList options={long} selection={port} onClose={() => {}} />, box);
    flush();
    const of = (label: string) =>
      [...box.querySelectorAll<HTMLElement>('[role="option"]')].find((o) => o.textContent === label)!;
    expect([of('Option 1').getAttribute('data-block'), of('Option 10').getAttribute('data-block')]).toEqual([
      null,
      null,
    ]);
    const field = box.querySelector<HTMLInputElement>('input')!;
    field.value = 'Option 1';
    field.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    expect([of('Option 1').getAttribute('data-block'), of('Option 10').getAttribute('data-block')]).toEqual([
      'first',
      'last',
    ]);
    dispose();
  });

  it('a member is the selected fill only (no accent, no check), neighbours one block, the focus a ring inside', () => {
    const css = readFileSync(path.resolve(import.meta.dirname, '..', '_generated', 'select.module.css.ts'), 'utf8');
    const at = css.indexOf('[aria-multiselectable="true"] .msui-select-option {');
    const rules = css.slice(at, css.indexOf('\n}', at));
    expect(rules).toMatch(
      /&\[aria-selected="true"\] \{\s*background: var\(--msui-control-active\);\s*color: var\(--msui-text\);\s*\}/,
    );
    expect(rules).toContain('border-end-end-radius: 0');
    expect(rules).toContain('border-start-start-radius: 0');
    expect(rules).toMatch(/&:focus-visible \{\s*outline: 2px solid var\(--msui-focus\);\s*outline-offset: -2px;/);
    expect(rules).toMatch(/& > \.msui-select-check \{\s*display: none;/);
  });
});
