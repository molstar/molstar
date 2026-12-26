/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until } from '@molstar/test-harness/wait';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { showPopovers } from '../../../testing/popovers.js';
import { flush as flushDom, render, Show } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { Select } from '../../select/select.js';
import { Popover } from '../popover.js';

let removePopoverStyle: (() => void) | undefined;
afterAll(() => removePopoverStyle?.());

beforeAll(() => {
  removePopoverStyle = showPopovers();
});

const flush = () => new Promise((r) => setTimeout(r, 0));
const press = (el: Element) => el.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, composed: true }));

afterEach(() => {
  document.body.innerHTML = '';
});

function mount() {
  const open = state(true);
  const onClose = vi.fn(() => open.set(false));
  const anchor = document.createElement('button');
  // another floating layer (a select's options, opened from inside the panel)
  const layer = document.createElement('div');
  layer.setAttribute('popover', 'manual');
  const option = document.createElement('button');
  layer.append(option);
  const outside = document.createElement('div');
  const container = document.createElement('div');
  document.body.append(anchor, container, layer, outside);
  render(
    () => (
      <Show when={open}>
        {() => (
          <Popover anchor={anchor} onClose={onClose} title="Scene defaults">
            <button type="button">Inside</button>
          </Popover>
        )}
      </Show>
    ),
    container,
  );
  return { open, onClose, anchor, option, outside, container };
}

describe('Popover', () => {
  it('takes the focus itself while nothing in it can (what it shows is still loading), so Tab goes on into it', async () => {
    const anchor = document.body.appendChild(document.createElement('button'));
    const container = document.body.appendChild(document.createElement('div'));
    anchor.focus();
    const dispose = render(
      () => (
        <Popover anchor={anchor} onClose={() => {}} title="View">
          <p>Loading</p>
        </Popover>
      ),
      container,
    );
    const dialog = document.querySelector<HTMLElement>('[role=dialog]')!;
    await until(() => expect(document.activeElement).toBe(dialog));
    expect(dialog.tabIndex).toBe(-1);
    dispose();
  });

  it('is a dialog named by its title; a press inside it, on its button or in another layer keeps it', async () => {
    const { onClose, anchor, option } = mount();
    await flush();
    const dialog = document.querySelector('[role=dialog]')!;
    expect(dialog.getAttribute('aria-label')).toBe('Scene defaults');
    press(dialog.querySelector('button')!);
    press(anchor);
    press(option);
    expect(onClose).not.toHaveBeenCalled();
  });

  it('closes on a press outside, and on Escape with the focus back', async () => {
    const a = mount();
    await flush();
    press(a.outside);
    expect(a.onClose).toHaveBeenCalledWith();

    const b = mount();
    await flush();
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(b.onClose).toHaveBeenCalledWith(true);
  });

  it('leaves Escape to a layer it opened while the focus is there', async () => {
    const { onClose, option } = mount();
    await flush();
    option.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, composed: true }));
    expect(onClose).not.toHaveBeenCalled();
  });

  it('a Select nested in its panel takes Escape and Tab first: only the innermost layer closes', async () => {
    const open = state(true);
    const onClose = vi.fn(() => open.set(false));
    const anchor = document.createElement('button');
    const container = document.createElement('div');
    document.body.append(anchor, container);
    render(
      () => (
        <Show when={open}>
          {() => (
            <Popover anchor={anchor} onClose={onClose} title="Scene defaults">
              <Select
                aria-label="Letter"
                options={[
                  ['a', 'Alpha'],
                  ['b', 'Beta'],
                ]}
                value="a"
              />
            </Popover>
          )}
        </Show>
      ),
      container,
    );
    await flush();
    const button = container.querySelector<HTMLButtonElement>('[aria-haspopup=listbox]')!;
    const listbox = () => container.querySelector('[role=listbox]');
    // The panel puts the focus on its first control in the next frame: on the select's button.
    await until(() => expect(document.activeElement).toBe(button));
    button.click();
    await flush();
    const option = container.querySelector<HTMLElement>('[role=option]')!;
    expect(document.activeElement).toBe(option);
    option.dispatchEvent(
      new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, composed: true, cancelable: true }),
    );
    flushDom();
    expect(listbox()).toBeNull();
    expect(onClose).not.toHaveBeenCalled();
    expect(document.activeElement).toBe(button);

    // Tab in the list: the list closes (the focus on its button, Tab goes on from there); the panel stays.
    button.click();
    await flush();
    const first = container.querySelector<HTMLElement>('[role=option]')!;
    first.dispatchEvent(new KeyboardEvent('keydown', { key: 'Tab', bubbles: true, composed: true, cancelable: true }));
    flushDom();
    expect(listbox()).toBeNull();
    expect(onClose).not.toHaveBeenCalled();
    expect(document.activeElement).toBe(button);

    // A press in the panel closes the list, not the panel.
    button.click();
    await flush();
    container
      .querySelector('[role=dialog]')!
      .dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, composed: true }));
    flushDom();
    expect(listbox()).toBeNull();
    expect(onClose).not.toHaveBeenCalled();

    // Escape with the focus in the panel itself closes the panel.
    button.dispatchEvent(
      new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, composed: true, cancelable: true }),
    );
    expect(onClose).toHaveBeenCalledWith(true);
  });
});
