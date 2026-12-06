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
import { ListSelection } from '../../../selection/list-selection.js';
import { state } from '../../../state.js';
import { OptionList, type SelectOption } from '../select.js';

// An option list of many (styles §10, selection §1): members drawn and picked through the grammar, the list open;
// Escape clears the members first (the list claims it), then closes the list.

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
  const selection = new ListSelection<string>({
    port: { value: selected, set: (keys) => selected.set(new Set(keys)), clear: () => selected.set(new Set()) },
    rows: () => options.map((o) => o[0]),
  });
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
  return { selected, listbox, option, lit, click, key, close, dispose };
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

  it('Mod+A selects every option; Escape clears the members, then closes the list', () => {
    const t = mount();
    expect(t.listbox.closest('[data-msui-escape]')).toBeNull();
    t.key({ key: 'a', ctrlKey: true });
    expect([...t.selected.value]).toEqual(['a', 'b', 'c', 'd']);
    // members: the list claims Escape from the layers (dismiss.ts), so it clears them
    expect(t.listbox.closest('[data-msui-escape="own"]')).not.toBeNull();
    expect(t.key({ key: 'Escape' }).defaultPrevented).toBe(true);
    expect(t.selected.value.size).toBe(0);
    expect(t.close).not.toHaveBeenCalled();
    // none: the claim goes, and Escape is the list's layer's (it closes)
    expect(t.listbox.closest('[data-msui-escape]')).toBeNull();
    t.key({ key: 'Escape' });
    expect(t.close).toHaveBeenCalledTimes(1);
    t.dispose();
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
