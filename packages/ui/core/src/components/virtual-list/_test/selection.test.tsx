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

describe('VirtualList with a selection: one Tab stop', () => {
  function mountMany(n: number, members: string[] = []) {
    const keys = Array.from({ length: n }, (_, i) => `k${i}`);
    const items = state<readonly string[]>(keys);
    const selected = state<ReadonlySet<string>>(new Set(members));
    const selection = new ListSelection<string>({
      port: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
      rows: () => items.value,
    });
    const container = document.createElement('div');
    const before = document.createElement('button');
    container.append(before);
    document.body.append(container);
    const host = document.createElement('div');
    container.append(host);
    const dispose = render(
      () => (
        <VirtualList items={items.asReadonly} itemKey={(k) => k} selection={selection} role="listbox" aria-label="L">
          {(k) => <ViewRow role="option" tabIndex={-1} label={k} data-k={k} />}
        </VirtualList>
      ),
      host,
    );
    flush();
    const list = host.querySelector<HTMLElement>('[role="listbox"]')!;
    const row = (k: string) => host.querySelector<HTMLElement>(`[data-k="${k}"]`);
    /** The list's Tab stops: the elements with `tabindex="0"` (the list itself or a row). */
    const stops = () =>
      [list, ...list.querySelectorAll<HTMLElement>('[data-k]')]
        .filter((el) => el.tabIndex === 0)
        .map((el) => el.dataset.k ?? 'list');
    /** A Tab from the button before the list: the focus to its one stop. */
    const tab = () => {
      before.focus();
      const at = stops();
      expect(at).toHaveLength(1);
      (at[0] === 'list' ? list : row(at[0])!).focus();
      flush();
    };
    const focused = () => (document.activeElement as HTMLElement | null)?.dataset.k;
    return { items, selected, list, row, stops, tab, focused, before, dispose };
  }

  it('is the first row with no member, the last member else; Tab rings it', () => {
    const t = mountMany(6);
    expect(t.stops()).toEqual(['k0']);
    t.selected.set(new Set(['k1', 'k3']));
    flush();
    expect(t.stops()).toEqual(['k3']);
    t.tab();
    expect(t.focused()).toBe('k3');
    t.dispose();
  });

  it('follows the focus (the arrows’ cursor); Tab back into the list rings the last member', () => {
    const t = mountMany(6);
    t.tab();
    expect(t.focused()).toBe('k0');
    document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
    flush();
    expect(t.focused()).toBe('k1');
    expect(t.stops()).toEqual(['k1']);
    // the focus out of the list: the stop is the last member (a member set elsewhere meanwhile too), so Tab rings it
    t.before.focus();
    flush();
    expect(t.stops()).toEqual(['k1']);
    t.selected.set(new Set(['k4']));
    flush();
    expect(t.stops()).toEqual(['k4']);
    t.tab();
    expect(t.focused()).toBe('k4');
    expect(t.stops()).toEqual(['k4']);
    t.dispose();
  });

  it('a focus given back to a row from outside (a menu closing, the window refocused) stays on that row', () => {
    const t = mountMany(6, ['k4']);
    t.before.focus();
    t.row('k1')!.focus();
    flush();
    expect(t.focused()).toBe('k1');
    expect(t.stops()).toEqual(['k1']);
    // from nowhere (the window regaining the focus)
    t.row('k1')!.blur();
    t.row('k2')!.focus();
    flush();
    expect(t.focused()).toBe('k2');
    t.dispose();
  });

  it('a member scrolled out of the window: the list is the stop, and gives the focus on to that row', () => {
    const t = mountMany(500, ['k400']);
    expect(t.row('k400')).toBeNull();
    expect(t.stops()).toEqual(['list']);
    t.tab();
    expect(t.focused()).toBe('k400');
    expect(t.stops()).toEqual(['k400']);
    t.dispose();
  });

  it('a focused row filtered out gives the focus to the list; its next key moves from the stop', () => {
    const t = mountMany(6);
    t.tab();
    document.activeElement!.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
    flush();
    expect(t.focused()).toBe('k1');
    t.items.set(['k0', 'k2', 'k3']);
    flush();
    expect(document.activeElement).toBe(t.list);
    expect(t.stops()).toEqual(['k0']);
    t.list.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true, cancelable: true }));
    flush();
    expect(t.focused()).toBe('k2');
    t.dispose();
  });
});

describe('VirtualList with a selection: a row made anew', () => {
  it('a focused row made again for a new value under its key keeps the focus (on its new element)', async () => {
    const items = state<readonly { id: string; n: number }[]>(['a', 'b', 'c'].map((id) => ({ id, n: 0 })));
    const selected = state<ReadonlySet<string>>(new Set());
    const selection = new ListSelection<string>({
      port: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
      rows: () => items.value.map((r) => r.id),
    });
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <VirtualList items={items.asReadonly} itemKey={(r) => r.id} selection={selection} aria-label="L">
          {(r) => <ViewRow role="option" tabIndex={-1} label={`${r.id} ${r.n}`} data-k={r.id} />}
        </VirtualList>
      ),
      container,
    );
    flush();
    const row = (k: string) => container.querySelector<HTMLElement>(`[data-k="${k}"]`)!;
    row('a').focus();
    // a derived row object a key (as an app's rows after each selection change): every row made again
    for (let n = 1; n <= 2; n++) {
      const before = row('b');
      document.activeElement!.dispatchEvent(
        new KeyboardEvent('keydown', { key: 'ArrowDown', shiftKey: n === 2, bubbles: true, cancelable: true }),
      );
      flush();
      items.set(items.value.map((r) => ({ ...r, n })));
      flush();
      await Promise.resolve();
      expect(row('b')).not.toBe(before);
      expect(document.activeElement).toBe(row(n === 1 ? 'b' : 'c'));
    }
    dispose();
  });
});

describe('VirtualList with a selection: its role and name', () => {
  it('is a listbox by default; a list with no name is warned about', () => {
    const warn = vi.spyOn(console, 'warn').mockImplementation(() => {});
    const items = state<readonly string[]>(['a', 'b']);
    const selected = state<ReadonlySet<string>>(new Set());
    const selection = new ListSelection<string>({
      port: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
      rows: () => items.value,
    });
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <VirtualList items={items.asReadonly} itemKey={(k) => k} selection={selection}>
          {(k) => <ViewRow role="option" tabIndex={-1} label={k} />}
        </VirtualList>
      ),
      container,
    );
    flush();
    expect(container.querySelector('[role="listbox"][aria-multiselectable="true"]')).not.toBeNull();
    expect(warn).toHaveBeenCalledTimes(1);
    dispose();
  });
});

describe('a press in a VirtualList row', () => {
  it('focuses the row; one on a label in the row leaves the focus on its field (a label is the field’s)', () => {
    const items = state<readonly string[]>(ids);
    const selected = state<ReadonlySet<string>>(new Set());
    const selection = new ListSelection<string>({
      port: { value: selected, set: (keys) => selected.set(new Set(keys)), clear: () => selected.set(new Set()) },
      rows: () => items.value,
    });
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <VirtualList items={items.asReadonly} itemKey={(k) => k} selection={selection} role="listbox" aria-label="List">
          {(k) => (
            <ViewRow
              role="option"
              tabIndex={-1}
              label={k}
              data-k={k}
              trailing={
                <span>
                  <label data-label={k}>Note</label>
                  <input type="text" aria-label={`Note ${k}`} data-field={k} />
                </span>
              }
            />
          )}
        </VirtualList>
      ),
      container,
    );
    flush();
    const row = (k: string) => container.querySelector<HTMLElement>(`[data-k="${k}"]`)!;
    row('b').dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(document.activeElement).toBe(row('b'));
    const field = container.querySelector<HTMLInputElement>('[data-field="c"]')!;
    field.focus();
    container
      .querySelector<HTMLElement>('[data-label="c"]')!
      .dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    expect(document.activeElement).toBe(field);
    dispose();
  });
});

describe('a tap in a VirtualList', () => {
  it('the focus a touch sends the list after its pointerup is not sent on to the last member; the next one in is', () => {
    const t = mount();
    t.selected.set(new Set(['c']));
    flush();
    // a touch: pointerdown, pointerup, then the compatibility mousedown's focus, then the click
    t.row('a').dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    document.dispatchEvent(new PointerEvent('pointerup', { bubbles: true }));
    t.list.focus();
    flush();
    expect(document.activeElement).toBe(t.list);
    t.click('a');
    expect(document.activeElement).toBe(t.row('a'));
    expect(t.lit()).toEqual(['a']);
    t.row('a').blur();
    t.selected.set(new Set(['b']));
    flush();
    t.list.tabIndex = 0;
    t.list.focus();
    flush();
    expect(document.activeElement).toBe(t.row('b'));
    t.dispose();
  });
});

describe('Shift+End in a long VirtualList', () => {
  it('brings the last row into the window, focuses it and ranges to it from the anchor (selection §1)', () => {
    const keys = Array.from({ length: 1000 }, (_, i) => `r${i}`);
    const items = state<readonly string[]>(keys);
    const selected = state<ReadonlySet<string>>(new Set());
    const selection = new ListSelection<string>({
      port: { value: selected, set: (k) => selected.set(new Set(k)), clear: () => selected.set(new Set()) },
      rows: () => items.value,
    });
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <VirtualList items={items.asReadonly} itemKey={(k) => k} selection={selection} aria-label="Rows">
          {(k) => <ViewRow role="option" tabIndex={-1} label={k} data-k={k} />}
        </VirtualList>
      ),
      container,
    );
    flush();
    const row = (k: string) => container.querySelector<HTMLElement>(`[data-k="${k}"]`);
    // the window holds the first rows only
    expect(row('r999')).toBeNull();
    row('r2')!.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true }));
    flush();
    const e = new KeyboardEvent('keydown', { key: 'End', shiftKey: true, bubbles: true, cancelable: true });
    document.activeElement!.dispatchEvent(e);
    flush();
    expect(e.defaultPrevented).toBe(true);
    expect(row('r999')).not.toBeNull();
    expect(document.activeElement).toBe(row('r999'));
    expect(selected.value.size).toBe(998);
    expect(selected.value.has('r2') && selected.value.has('r999') && !selected.value.has('r1')).toBe(true);
    dispose();
  });
});
