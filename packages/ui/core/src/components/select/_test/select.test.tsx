/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { accessibleName } from '../../../testing/axe.js';
import { showPopovers } from '../../../testing/popovers.js';
import { flush as flushDom, render, Show } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { Floating, MenuPopover, OptionList, Select } from '../select.js';

let removePopoverStyle: (() => void) | undefined;
afterAll(() => removePopoverStyle?.());

beforeAll(() => {
  removePopoverStyle = showPopovers();
});

const key = (el: Element, k: string) =>
  el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, composed: true, cancelable: true }));

const flush = () => new Promise((r) => setTimeout(r, 0));

afterEach(() => {
  document.body.innerHTML = '';
});

describe('Select', () => {
  it('its button is named by its name and the option it shows, followed as it changes (WCAG 2.5.3)', async () => {
    const value = state('a');
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Select
          aria-label="Letter"
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
          ]}
          value={value}
        />
      ),
      container,
    );
    flushDom();
    const button = container.querySelector<HTMLButtonElement>('button')!;
    expect(button.textContent!.trim()).toBe('Alpha');
    expect(accessibleName(button)).toBe('Letter Alpha');
    value.set('b');
    flushDom();
    expect(accessibleName(button)).toBe('Letter Beta');
    // with no name of its own, the option it shows names it
    container.remove();
    const bare = document.createElement('div');
    document.body.append(bare);
    render(() => <Select options={[['a', 'Alpha']]} value="a" />, bare);
    flushDom();
    expect(accessibleName(bare.querySelector('button')!)).toBe('Alpha');
  });

  it('a disabled option is listed greyed with its reason, and a press on it picks nothing', async () => {
    const value = state('a');
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Select
          placement="inline"
          aria-label="Letter"
          disabled={{ b: 'Needs two' }}
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
          ]}
          value={value}
          onChange={(v) => value.set(v)}
        />
      ),
      container,
    );
    container.querySelector<HTMLButtonElement>('button[aria-haspopup=listbox]')!.click();
    flushDom();
    await flush();
    const beta = [...container.querySelectorAll<HTMLButtonElement>('[role=option]')][1];
    expect(beta.getAttribute('aria-disabled')).toBe('true');
    expect(beta.getAttribute('data-tip')).toBe('Needs two');
    beta.click();
    flushDom();
    expect(value.value).toBe('a');
    expect(container.querySelector('[role=listbox]')).not.toBeNull();
  });

  it('a disabled option: its label its name, its reason its description; the keyboard skips it', async () => {
    const value = state('b');
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Select
          placement="inline"
          aria-label="Letter"
          disabled={{ b: 'Needs two', c: 'Needs three' }}
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
            ['c', 'Gamma'],
            ['d', 'Delta'],
          ]}
          value={value}
          onChange={(v) => value.set(v)}
        />
      ),
      container,
    );
    container.querySelector<HTMLButtonElement>('button[aria-haspopup=listbox]')!.click();
    flushDom();
    await flush();
    const options = [...container.querySelectorAll<HTMLButtonElement>('[role=option]')];
    const [alpha, beta, , delta] = options;
    const byId = (ids: string | null) =>
      (ids ?? '')
        .split(' ')
        .map((id) => document.getElementById(id)?.textContent)
        .join(' ');
    // The reason shows in the row and is its description; the name is the label alone.
    expect(byId(beta.getAttribute('aria-labelledby'))).toBe('Beta');
    expect(byId(beta.getAttribute('aria-describedby'))).toBe('Needs two');
    expect(beta.textContent).toContain('Needs two');
    expect(alpha.hasAttribute('aria-describedby')).toBe(false);
    // The current option is unavailable: the focus goes to the first that is.
    expect(document.activeElement).toBe(alpha);
    key(alpha, 'ArrowDown');
    expect(document.activeElement).toBe(delta);
    key(delta, 'ArrowUp');
    expect(document.activeElement).toBe(alpha);
    key(alpha, 'End');
    expect(document.activeElement).toBe(delta);
    key(delta, 'Enter');
    delta.click();
    expect(value.value).toBe('d');
  });

  it('a press on a disabled option leaves the focus where it was; the arrows go on from there', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Select
          placement="inline"
          aria-label="Letter"
          disabled={{ b: 'Needs two' }}
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
            ['c', 'Gamma'],
          ]}
          value="a"
        />
      ),
      container,
    );
    container.querySelector<HTMLButtonElement>('button[aria-haspopup=listbox]')!.click();
    await flush();
    const [alpha, beta, gamma] = [...container.querySelectorAll<HTMLButtonElement>('[role=option]')];
    expect(document.activeElement).toBe(alpha);
    const down = new MouseEvent('mousedown', { bubbles: true, cancelable: true });
    beta.dispatchEvent(down);
    expect(down.defaultPrevented).toBe(true);
    beta.click();
    expect(document.activeElement).toBe(alpha);
    key(alpha, 'ArrowDown');
    expect(document.activeElement).toBe(gamma);
  });

  it('every option disabled: the list itself takes the focus, and Escape closes it', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Select
          placement="inline"
          aria-label="Letter"
          disabled={{ a: 'No', b: 'Neither' }}
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
          ]}
          value="a"
        />
      ),
      container,
    );
    const button = container.querySelector<HTMLButtonElement>('button[aria-haspopup=listbox]')!;
    button.click();
    await flush();
    const listbox = container.querySelector<HTMLElement>('[role=listbox]')!;
    expect(document.activeElement).toBe(listbox);
    key(listbox, 'ArrowDown');
    expect(document.activeElement).toBe(listbox);
    key(listbox, 'Escape');
    flushDom();
    expect(container.querySelector('[role=listbox]')).toBeNull();
    expect(document.activeElement).toBe(button);
  });

  it('the unavailable options follow their state while the list is open', async () => {
    const disabled = state<Record<string, string> | undefined>(undefined);
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Select
          placement="inline"
          aria-label="Letter"
          disabled={disabled}
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
          ]}
          value="a"
        />
      ),
      container,
    );
    container.querySelector<HTMLButtonElement>('button[aria-haspopup=listbox]')!.click();
    await flush();
    const beta = container.querySelectorAll<HTMLButtonElement>('[role=option]')[1];
    expect(beta.hasAttribute('aria-disabled')).toBe(false);
    disabled.set({ b: 'Needs two' });
    flushDom();
    expect(beta.getAttribute('aria-disabled')).toBe('true');
    expect(document.getElementById(beta.getAttribute('aria-describedby')!)?.textContent).toBe('Needs two');
    disabled.set(undefined);
    flushDom();
    expect(beta.hasAttribute('aria-disabled')).toBe(false);
    expect(beta.hasAttribute('aria-describedby')).toBe(false);
  });

  it('inline (`placement="inline"`): expands on the current option, moves with arrows, picks, closes on Escape and outside', async () => {
    const value = state('b');
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Select
          placement="inline"
          aria-label="Letter"
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
            ['c', 'Gamma'],
          ]}
          value={value}
          onChange={(v) => value.set(v)}
        />
      ),
      container,
    );
    const button = container.querySelector('button[aria-haspopup=listbox]') as HTMLButtonElement;
    expect(button.textContent).toBe('Beta');
    expect(button.getAttribute('aria-expanded')).toBe('false');
    button.click();
    await flush();
    expect(button.getAttribute('aria-expanded')).toBe('true');
    const options = () => [...container.querySelectorAll('[role=option]')] as HTMLButtonElement[];
    expect(document.activeElement).toBe(options()[1]);
    options()[1].dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
    expect(document.activeElement).toBe(options()[2]);
    options()[2].click();
    expect(value.value).toBe('c');
    expect(button.textContent).toBe('Gamma');
    expect(container.querySelector('[role=listbox]')).toBeNull();

    button.click();
    await flush();
    options()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(container.querySelector('[role=listbox]')).toBeNull();

    button.click();
    document.body.dispatchEvent(new Event('pointerdown', { bubbles: true }));
    expect(container.querySelector('[role=listbox]')).toBeNull();
  });

  it('opens over its field by default, in the top layer, and the layout keeps its place', async () => {
    const value = state('b');
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Select
          aria-label="Letter"
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
          ]}
          value={value}
          onChange={(v) => value.set(v)}
        />
      ),
      container,
    );
    const select = container.firstElementChild as HTMLElement;
    const button = select.querySelector('button') as HTMLButtonElement;
    button.click();
    await flush();
    const floating = select.querySelector<HTMLElement>('[popover]')!;
    expect(floating.dataset.placement).toBe('over');
    expect(floating.querySelector('[role=listbox]')).not.toBeNull();
    // Only the floating layer was added: nothing in the flow under the field.
    expect([...select.children].filter((c) => c !== button && c !== floating && c.nodeType === 1)).toEqual([]);
    floating.querySelectorAll<HTMLButtonElement>('[role=option]')[0].click();
    expect(value.value).toBe('a');
    expect(select.querySelector('[popover]')).toBeNull();
  });

  it('takes a plain value', () => {
    const container = document.createElement('div');
    document.body.append(container);
    render(() => <Select options={[['x', 'Ex']]} value="x" />, container);
    expect(container.querySelector('button')?.textContent).toBe('Ex');
  });

  it('uncontrolled (a plain value or none): a pick shows on the button', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    const onChange = vi.fn();
    render(
      () => (
        <Select
          options={[
            ['x', 'Ex'],
            ['y', 'Why'],
          ]}
          value="x"
          onChange={onChange}
        />
      ),
      container,
    );
    const button = container.querySelector('button')!;
    button.click();
    await flush();
    container.querySelectorAll<HTMLButtonElement>('[role=option]')[1].click();
    flushDom();
    expect(onChange).toHaveBeenCalledWith('y');
    expect(button.textContent).toBe('Why');
  });

  it('closed from the list (a pick, Escape, Tab), the focus goes back to its button; its rows are no Tab stops', async () => {
    for (const placement of ['over', 'below', 'inline'] as const) {
      const container = document.createElement('div');
      document.body.append(container);
      render(
        () => (
          <Select
            placement={placement}
            options={[
              ['a', 'Alpha'],
              ['b', 'Beta'],
            ]}
            value="a"
          />
        ),
        container,
      );
      const button = container.querySelector<HTMLButtonElement>('[aria-haspopup=listbox]')!;
      const options = () => [...container.querySelectorAll<HTMLButtonElement>('[role=option]')];
      button.click();
      await flush();
      expect(options().map((o) => o.tabIndex)).toEqual([-1, -1]);
      expect(document.activeElement).toBe(options()[0]);
      options()[1].focus();
      options()[1].click();
      flushDom();
      expect(container.querySelector('[role=listbox]')).toBeNull();
      expect(document.activeElement).toBe(button);

      for (const k of ['Escape', 'Tab']) {
        button.click();
        await flush();
        key(options()[0], k);
        flushDom();
        expect(container.querySelector('[role=listbox]')).toBeNull();
        expect(document.activeElement).toBe(button);
      }
      container.remove();
    }
  });

  it("a press on another select's open button closes this one's list (no global query for open buttons)", async () => {
    const container = document.createElement('div');
    document.body.append(container);
    const opts = [['a', 'A'] as const];
    render(
      () => (
        <>
          <Select placement="inline" options={opts} value="a" />
          <Select placement="inline" options={opts} value="a" />
        </>
      ),
      container,
    );
    const [one, two] = container.querySelectorAll<HTMLButtonElement>('[aria-haspopup=listbox]');
    one.click();
    await flush();
    // The other's button, marked open (as a form row's own select would be).
    two.setAttribute('aria-expanded', 'true');
    two.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, composed: true }));
    flushDom();
    expect(container.querySelector('[role=listbox]')).toBeNull();
  });
});

describe('MenuPopover', () => {
  function mount() {
    const open = state(true);
    const onClose = vi.fn(() => open.set(false));
    const anchor = document.createElement('button');
    const elsewhere = document.createElement('input');
    const container = document.createElement('div');
    document.body.append(anchor, elsewhere, container);
    render(
      () => (
        <Show when={open}>
          {() => (
            <MenuPopover anchor={anchor} onClose={onClose} aria-label="Row">
              <button type="button" role="menuitem">
                Rename
              </button>
            </MenuPopover>
          )}
        </Show>
      ),
      container,
    );
    return { onClose, elsewhere, container };
  }

  it('takes its own Escape (in it), not one pressed elsewhere on the page; Tab closes it', async () => {
    const a = mount();
    await flush();
    key(a.elsewhere, 'Escape');
    expect(a.onClose).not.toHaveBeenCalled();
    key(a.container.querySelector('[role=menuitem]')!, 'Escape');
    expect(a.onClose).toHaveBeenCalledWith(true);

    document.body.innerHTML = '';
    const b = mount();
    await flush();
    key(b.container.querySelector('[role=menuitem]')!, 'Tab');
    expect(b.onClose).toHaveBeenCalledWith(true);
  });
});

describe('OptionList', () => {
  it('marks the current option through a keyed selector: a change rewrites the two options it concerns', async () => {
    const value = state('a');
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <OptionList
          options={[
            ['a', 'A'],
            ['b', 'B'],
            ['c', 'C'],
          ]}
          value={value}
          onPick={() => {}}
          onClose={() => {}}
        />
      ),
      container,
    );
    const options = [...container.querySelectorAll('[role=option]')];
    const selected = () => options.map((o) => o.getAttribute('aria-selected'));
    expect(selected()).toEqual(['true', 'false', 'false']);
    const writes = vi.fn();
    const observer = new MutationObserver((records) => writes(records.map((r) => r.target)));
    for (const o of options) observer.observe(o, { attributes: true, attributeFilter: ['aria-selected'] });
    value.set('c');
    flushDom();
    expect(selected()).toEqual(['false', 'false', 'true']);
    await Promise.resolve();
    expect(new Set(writes.mock.calls.flat(2))).toEqual(new Set([options[0], options[2]]));
    observer.disconnect();
  });
});

describe('Floating', () => {
  it('places itself again when its anchor or its column resizes (never wider than its column)', async () => {
    const observed: Element[] = [];
    let callback: (() => void) | undefined;
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: () => void) {
          callback = fn;
        }
        observe(el: Element) {
          observed.push(el);
        }
        disconnect() {}
      },
    );
    const anchor = document.createElement('button');
    const column = document.createElement('div');
    document.body.append(column, anchor);
    let width = 200;
    column.getBoundingClientRect = () =>
      ({ top: 0, bottom: 100, left: 5, right: 5 + width, width, height: 100, x: 5, y: 0 }) as DOMRect;
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Floating anchor={anchor} column={column}>
          <div />
        </Floating>
      ),
      container,
    );
    const floating = container.firstElementChild as HTMLElement;
    await flush();
    expect(observed).toEqual([floating, anchor, column]);
    expect(floating.style.width).toBe('200px');
    width = 150;
    callback!();
    expect(floating.style.width).toBe('150px');
  });

  it('hides while its anchor is out of the window, and shows when it is back', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    let top = 100;
    anchor.getBoundingClientRect = () =>
      ({ top, bottom: top + 20, left: 10, right: 110, width: 100, height: 20, x: 10, y: top }) as DOMRect;
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Floating anchor={anchor}>
          <div />
        </Floating>
      ),
      container,
    );
    const floating = container.firstElementChild as HTMLElement;
    await flush();
    expect(floating.hidden).toBe(false);
    top = -50;
    window.dispatchEvent(new Event('scroll'));
    expect(floating.hidden).toBe(true);
    top = 100;
    window.dispatchEvent(new Event('scroll'));
    expect(floating.hidden).toBe(false);
    container.remove();
    anchor.remove();
  });

  it('over: centers the current option on its anchor, measured once', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    const rect = (top: number, height: number) =>
      ({ top, bottom: top + height, left: 10, right: 110, width: 100, height, x: 10, y: top }) as DOMRect;
    anchor.getBoundingClientRect = () => rect(100, 20);
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Floating anchor={anchor} placement="over">
          <div role="option" aria-selected="false" />
          <div role="option" aria-selected="true" />
        </Floating>
      ),
      container,
    );
    const floating = container.firstElementChild as HTMLElement;
    floating.getBoundingClientRect = () => rect(0, 100);
    const [, current] = floating.querySelectorAll<HTMLElement>('[role=option]');
    const read = vi.fn(() => rect(52, 24));
    current.getBoundingClientRect = read;
    await flush();
    // The option's middle (52 + 12 into the list) on the anchor's (100 + 10): the list's top at 46.
    expect(floating.style.top).toBe('46px');
    expect(floating.style.left).toBe('10px');
    document.dispatchEvent(new Event('scroll'));
    expect(read).toHaveBeenCalledTimes(1);
    expect(floating.style.top).toBe('46px');
  });

  it('below: a select’s list gets the room on its side, less than its height: it never covers its field', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    const option = (i: number) => [`${i}`, `Option ${i}`] as const;
    render(
      () => <Select placement="below" options={Array.from({ length: 9 }, (_, i) => option(i))} value="4" />,
      container,
    );
    const select = container.firstElementChild as HTMLElement;
    let top = 130;
    select.getBoundingClientRect = () =>
      ({ top, bottom: top + 20, left: 10, right: 110, width: 100, height: 20, x: 10, y: top }) as DOMRect;
    // jsdom lays nothing out: a list of 240 px, or of the room the layer gives it (select.module.css)
    const given = (el: HTMLElement) => el.style.getPropertyValue('--msui-floating-room');
    const height = vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockImplementation(function (
      this: HTMLElement,
    ) {
      return Math.min(240, Number.parseFloat(given(this)) || 240);
    });
    // less room above than below: the list stays under its field
    const innerHeight = vi.spyOn(window, 'innerHeight', 'get').mockReturnValue(300);
    select.querySelector('button')!.click();
    await flush();
    const floating = select.querySelector<HTMLElement>('[popover]')!;
    const box = () => [floating.dataset.side, given(floating), floating.style.top];
    // 150 under the field, less the gap and the window's margin
    expect(box()).toEqual(['below', '140px', '152px']);
    innerHeight.mockReturnValue(900);
    window.dispatchEvent(new Event('resize'));
    expect(box()).toEqual(['below', '', '152px']);
    // more room above: over the field, its end a gap from it
    innerHeight.mockReturnValue(300);
    top = 200;
    window.dispatchEvent(new Event('resize'));
    expect(box()).toEqual(['above', '190px', '8px']);
    height.mockRestore();
    innerHeight.mockRestore();
    const css = readFileSync(
      resolve(process.cwd(), 'packages/ui/core/src/components/select/select.module.css'),
      'utf8',
    );
    expect(css).toMatch(/& > \.list \{\s*max-height: min\(240px, var\(--msui-floating-room\)\);/);
  });

  it('only an options list is given a room, its height read again: not a popover’s other content', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    anchor.getBoundingClientRect = () =>
      ({ top: 130, bottom: 150, left: 10, right: 110, width: 100, height: 20, x: 10, y: 130 }) as DOMRect;
    const read = vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(240);
    const innerHeight = vi.spyOn(window, 'innerHeight', 'get').mockReturnValue(300);
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <Floating anchor={anchor}>
          <div role="dialog" />
        </Floating>
      ),
      container,
    );
    await flush();
    const floating = container.firstElementChild as HTMLElement;
    expect([floating.dataset.side, floating.style.getPropertyValue('--msui-floating-room')]).toEqual(['below', '']);
    expect(read).toHaveBeenCalledTimes(1);
    dispose();
    read.mockRestore();
    innerHeight.mockRestore();
  });

  it('places itself on page scrolls, not on scrolls of its own content, and writes its min width once', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <Floating anchor={anchor}>
          <div class="list" />
        </Floating>
      ),
      container,
    );
    // its placements, by its own height read (once each): the anchor's place is also read once a frame, whenever one
    // falls (it follows a moved anchor)
    const floating = container.firstElementChild as HTMLElement;
    const placed = vi.fn(() => 0);
    Object.defineProperty(floating, 'offsetHeight', { get: placed });
    await flush();
    expect(placed).toHaveBeenCalledTimes(1);
    const minWidth = vi.spyOn(floating.style, 'minWidth', 'set');

    floating.querySelector('.list')!.dispatchEvent(new Event('scroll'));
    expect(placed).toHaveBeenCalledTimes(1);

    document.dispatchEvent(new Event('scroll'));
    expect(placed).toHaveBeenCalledTimes(2);
    expect(minWidth).not.toHaveBeenCalled();

    dispose();
    document.dispatchEvent(new Event('scroll'));
    expect(placed).toHaveBeenCalledTimes(2);
  });

  it('records the side it took, a flip included, for its entrance; its rise offsets are its own', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    const rect = (top: number, height: number) =>
      ({ top, bottom: top + height, left: 10, right: 110, width: 100, height, x: 10, y: top }) as DOMRect;
    // Near the bottom of the window: a list asked below opens above.
    anchor.getBoundingClientRect = () => rect(window.innerHeight - 30, 20);
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <Floating anchor={anchor}>
          <div class="list" />
        </Floating>
      ),
      container,
    );
    const floating = container.firstElementChild as HTMLElement;
    Object.defineProperty(floating, 'offsetHeight', { value: 200 });
    await flush();
    expect(floating.dataset.side).toBe('above');
    anchor.getBoundingClientRect = () => rect(40, 20);
    document.dispatchEvent(new Event('scroll'));
    expect(floating.dataset.side).toBe('below');
    dispose();
    // Custom properties inherit: the floating layer sets both offsets itself before its side's, so a layer inside
    // another (a select in a popover) never rises by its parent's.
    // The source (the generated module keeps its text in the registry); tests run from the repository's root.
    const css = readFileSync(
      resolve(process.cwd(), 'packages/ui/core/src/components/select/select.module.css'),
      'utf8',
    );
    const base = /\n\.floating \{[^}]*?--msui-rise-x: 0px;\s*--msui-rise-y: 0px;/;
    expect(css).toMatch(base);
  });
});
