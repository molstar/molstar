/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import path from 'node:path';
import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { KeyPlatform } from '../../../commands/keys.js';
import { flush, render } from '../../../dom/index.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { ViewRow } from '../../../shell/view-frame.js';
import { state } from '../../../state.js';
import { VirtualList } from '../virtual-list.js';

// A virtual list takes a selection as a tree does (tree §1, selection §1): each row says whether it is a member, a
// press and the list's keys through the grammar, an Escape with nothing selected handed on; neighbours one block.

const ids = ['a', 'b', 'c', 'd'];
let mac: boolean;

beforeEach(() => {
  mac = KeyPlatform.mac;
  KeyPlatform.mac = false;
});

afterEach(() => {
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

function mount() {
  const items = state<readonly string[]>(ids);
  const selected = state<ReadonlySet<string>>(new Set());
  const selection = new ListSelection<string>({
    port: { value: selected, set: (keys) => selected.set(new Set(keys)), clear: () => selected.set(new Set()) },
    rows: () => items.value,
  });
  const outside: string[] = [];
  const container = document.createElement('div');
  container.addEventListener('keydown', (e) => outside.push(e.key));
  document.body.append(container);
  const dispose = render(
    () => (
      <VirtualList items={items.asReadonly} itemKey={(k) => k} selection={selection} role="listbox" aria-label="List">
        {(k) => (
          <ViewRow role="option" tabIndex={-1} label={k} data-k={k} aria-disabled={k === 'd' ? 'true' : undefined} />
        )}
      </VirtualList>
    ),
    container,
  );
  flush();
  const list = container.querySelector<HTMLElement>('[role="listbox"]')!;
  const row = (k: string) => container.querySelector<HTMLElement>(`[data-k="${k}"]`)!;
  const lit = () => ids.filter((k) => row(k).getAttribute('aria-selected') === 'true');
  const click = (k: string, init: MouseEventInit = {}) => {
    (row(k).querySelector('[data-tip-part]') ?? row(k)).dispatchEvent(
      new MouseEvent('click', { bubbles: true, ...init }),
    );
    flush();
  };
  const key = (init: KeyboardEventInit) => {
    const e = new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init });
    row('a').dispatchEvent(e);
    flush();
    return e;
  };
  return { items, selected, list, row, lit, click, key, outside, dispose };
}

describe('VirtualList selection', () => {
  it('is multiselectable; a press on a row (its parts too) goes through the grammar', () => {
    const t = mount();
    expect(t.list.getAttribute('aria-multiselectable')).toBe('true');
    expect(t.lit()).toEqual([]);
    t.click('b');
    expect(t.lit()).toEqual(['b']);
    t.click('a', { ctrlKey: true });
    expect(t.lit()).toEqual(['a', 'b']);
    t.click('c', { shiftKey: true });
    expect(t.lit()).toEqual(['a', 'b', 'c']);
    // an unavailable row takes no press
    t.click('d');
    expect(t.lit()).toEqual(['a', 'b', 'c']);
    t.dispose();
  });

  it("a Shift press on a row selects no text (the browser's extend of the text selection not done); a plain one does", () => {
    const t = mount();
    const down = (k: string, init: MouseEventInit = {}) => {
      const e = new MouseEvent('mousedown', { bubbles: true, cancelable: true, ...init });
      (t.row(k).querySelector('[data-tip-part]') ?? t.row(k)).dispatchEvent(e);
      return e.defaultPrevented;
    };
    expect(down('a')).toBe(false);
    expect(down('c', { shiftKey: true })).toBe(true);
    // a control in a row keeps its own press (a field its caret and Shift selection, a button its focus)
    for (const tag of ['input', 'button']) {
      const control = document.createElement(tag);
      t.row('b').append(control);
      const e = new MouseEvent('mousedown', { bubbles: true, cancelable: true, shiftKey: true });
      control.dispatchEvent(e);
      expect(e.defaultPrevented).toBe(false);
    }
    t.dispose();
  });

  it('Mod+A selects the shown rows; Escape clears, then goes on', () => {
    const t = mount();
    expect(t.key({ key: 'a', ctrlKey: true }).defaultPrevented).toBe(true);
    expect(t.lit()).toEqual(ids);
    expect(t.key({ key: 'Escape' }).defaultPrevented).toBe(true);
    expect(t.lit()).toEqual([]);
    expect(t.outside).toEqual([]);
    expect(t.key({ key: 'Escape' }).defaultPrevented).toBe(false);
    expect(t.outside).toEqual(['Escape']);
    t.dispose();
  });

  it('each member’s place in its run of members among the items (data-block); a filtered item joins a run', () => {
    const t = mount();
    t.selected.set(new Set(['a', 'b', 'd']));
    flush();
    const blocks = () => ids.map((k) => t.row(k)?.getAttribute('data-block') ?? null);
    expect(blocks()).toEqual(['first', 'last', null, null]);
    t.items.set(['a', 'b', 'd']);
    flush();
    expect(['a', 'b', 'd'].map((k) => t.row(k).getAttribute('data-block'))).toEqual(['first', 'middle', 'last']);
    t.dispose();
  });

  it('members next to each other are one block: the corners square where they meet', () => {
    const css = readFileSync(
      path.resolve(import.meta.dirname, '..', '_generated', 'virtual-list.module.css.ts'),
      'utf8',
    );
    const block = (selector: string) => {
      const at = css.indexOf(`${selector} {`);
      return at < 0 ? '' : css.slice(at, css.indexOf('}', at));
    };
    const first = block('.msui-virtual-list-window > [data-block="first"]');
    expect(first).toContain('border-end-start-radius: 0');
    expect(first).toContain('border-end-end-radius: 0');
    expect(block('.msui-virtual-list-window > [data-block="middle"]')).toContain('border-radius: 0');
    const last = block('.msui-virtual-list-window > [data-block="last"]');
    expect(last).toContain('border-start-start-radius: 0');
    expect(last).toContain('border-start-end-radius: 0');
    // a row lit from elsewhere: the lit step, a member keeping its fill; as light as a class, so a row's hover wins
    expect(block('.msui-virtual-list-window > :where([data-lit]:not([aria-selected="true"]))')).toContain(
      'background: var(--msui-control-lit)',
    );
  });
});
