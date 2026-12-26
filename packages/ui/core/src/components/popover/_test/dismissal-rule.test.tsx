/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush, render, Show } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { hover, stubPointerCapture } from '../../../testing/gestures.js';
import { showPopovers } from '../../../testing/popovers.js';
import { MenuPopover, Select } from '../../select/select.js';
import { TextInput } from '../../text-input/text-input.js';
import { Toolbar } from '../../toolbar/toolbar.js';
import { pressClosedMenu } from '../dismiss.js';
import { Popover } from '../popover.js';

// The dismissal rule (shell §4, Escape): Escape and a press outside close the topmost overlay wherever the focus is
// (on the canvas, in a panel, on the page), not on another surface that keeps its own (a window, a dialog it is not
// opened from); closed from the keyboard with the focus in it, the focus goes back to what opened it. One mechanism
// (`dismissable`) for every kind: a popover, a menu, a select's list, a toolbar's menu (the card's is the shell's test).

let removePopoverStyle: (() => void) | undefined;
beforeAll(() => {
  stubPointerCapture();
  removePopoverStyle = showPopovers();
});
afterAll(() => removePopoverStyle?.());
afterEach(() => {
  document.body.innerHTML = '';
});

const escape = (el: Element) =>
  el.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true, composed: true }));
const press = (el: Element) => el.dispatchEvent(new Event('pointerdown', { bubbles: true, composed: true }));
const settle = async () => {
  await new Promise((r) => setTimeout(r, 0));
  flush();
};

/** A page: a panel's button (elsewhere in the viewer) and a canvas that takes the focus, around the overlay's host. */
function page() {
  const panel = (<button type="button">Panel</button>) as HTMLButtonElement;
  const canvas = (<div tabIndex={0} data-canvas="" />) as HTMLElement;
  const host = document.createElement('div');
  document.body.append(panel, canvas, host);
  return { panel, canvas, host };
}

/** A popover or a menu from a button, its caller closing it without placing the focus (most callers). */
function fromButton(kind: 'popover' | 'menu') {
  const p = page();
  const open = state(false);
  const onClose = vi.fn(() => open.set(false));
  let anchor!: HTMLButtonElement;
  render(
    () => (
      <div>
        <button type="button" ref={(e: HTMLButtonElement) => (anchor = e)} onClick={() => open.set(true)}>
          Open
        </button>
        <Show when={open}>
          {() =>
            kind === 'popover' ? (
              <Popover anchor={anchor} onClose={onClose} title="Options">
                <button type="button">Inside</button>
              </Popover>
            ) : (
              <MenuPopover anchor={anchor} onClose={onClose} aria-label="Row">
                <button type="button" role="menuitem">
                  Rename
                </button>
              </MenuPopover>
            )
          }
        </Show>
      </div>
    ),
    p.host,
  );
  const layer = () => document.querySelector<HTMLElement>(kind === 'popover' ? '[role=dialog]' : '[role=menu]');
  return { ...p, open, onClose, anchor: () => anchor, layer };
}

describe('the dismissal rule, each overlay kind', () => {
  for (const kind of ['popover', 'menu'] as const) {
    it(`${kind}: Escape with the focus on the canvas or in a panel closes it`, async () => {
      for (const focus of ['canvas', 'panel'] as const) {
        const t = fromButton(kind);
        t.anchor().click();
        await settle();
        expect(t.layer()).not.toBeNull();
        t[focus].focus();
        escape(t[focus]);
        await settle();
        expect(t.layer()).toBeNull();
        document.body.innerHTML = '';
      }
    });

    it(`${kind}: Escape from inside it gives the focus back to its opener, whatever its caller does`, async () => {
      const t = fromButton(kind);
      t.anchor().click();
      await settle();
      const inside = t.layer()!.querySelector('button')!;
      inside.focus();
      escape(inside);
      await settle();
      expect(t.layer()).toBeNull();
      expect(document.activeElement).toBe(t.anchor());
    });

    it(`${kind}: a press outside it closes it`, async () => {
      const t = fromButton(kind);
      t.anchor().click();
      await settle();
      press(t.canvas);
      await settle();
      expect(t.layer()).toBeNull();
      // a menu's: its click does nothing on what is drawn there; the next press is its own
      expect(pressClosedMenu()).toBe(kind === 'menu');
      press(t.canvas);
      expect(pressClosedMenu()).toBe(false);
    });
  }

  it("a select's list: Escape with the focus in a panel closes it", async () => {
    const p = page();
    render(
      () => (
        <Select
          aria-label="Letter"
          options={[
            ['a', 'Alpha'],
            ['b', 'Beta'],
          ]}
          value="a"
        />
      ),
      p.host,
    );
    p.host.querySelector<HTMLButtonElement>('[aria-haspopup=listbox]')!.click();
    await settle();
    expect(document.querySelector('[role=listbox]')).not.toBeNull();
    p.panel.focus();
    escape(p.panel);
    await settle();
    expect(document.querySelector('[role=listbox]')).toBeNull();
  });

  it("a toolbar's menu opened on hover: Escape with the focus on the canvas closes it", async () => {
    const p = page();
    render(
      () => (
        <Toolbar
          groups={[
            {
              id: 'view',
              label: 'View',
              items: [
                {
                  id: 'select',
                  icon: 'mouse-pointer-2',
                  label: 'Select',
                  menu: [{ id: 'grain', label: 'Grain', run: () => {} }],
                },
              ],
            },
          ]}
        />
      ),
      p.host,
    );
    const button = p.host.querySelector<HTMLElement>('[data-toolbar-button]')!;
    p.canvas.focus();
    hover(button);
    await settle();
    expect(document.querySelector('[role=menu]')).not.toBeNull();
    escape(p.canvas);
    await settle();
    expect(document.querySelector('[role=menu]')).toBeNull();
    expect(document.activeElement).toBe(p.canvas);
  });

  it('not with the focus on another surface: a dialog it was not opened from keeps its Escape', async () => {
    const t = fromButton('popover');
    const other = (
      <div role="dialog" aria-label="Other">
        <button type="button">In the other</button>
      </div>
    ) as HTMLElement;
    document.body.append(other);
    t.anchor().click();
    await settle();
    const b = other.querySelector('button')!;
    b.focus();
    escape(b);
    await settle();
    expect(t.onClose).not.toHaveBeenCalled();
  });
});

describe('two overlay kinds live: a select opened in a popover', () => {
  it('Escape anywhere closes the topmost first (the list, then the popover), the focus back to each opener', async () => {
    const p = page();
    const open = state(false);
    let anchor!: HTMLButtonElement;
    render(
      () => (
        <div>
          <button type="button" ref={(e: HTMLButtonElement) => (anchor = e)} onClick={() => open.set(true)}>
            Options
          </button>
          <Show when={open}>
            {() => (
              <Popover anchor={anchor} onClose={() => open.set(false)} title="Options">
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
        </div>
      ),
      p.host,
    );
    anchor.click();
    await settle();
    const field = document.querySelector<HTMLButtonElement>('[role=dialog] [aria-haspopup=listbox]')!;
    field.click();
    await settle();
    expect(document.querySelector('[role=listbox]')).not.toBeNull();
    // From a panel: the list goes, the popover stays; again: the popover goes.
    p.panel.focus();
    escape(p.panel);
    await settle();
    expect(document.querySelector('[role=listbox]')).toBeNull();
    expect(document.querySelector('[role=dialog]')).not.toBeNull();
    escape(p.panel);
    await settle();
    expect(document.querySelector('[role=dialog]')).toBeNull();
    // From inside: the list's Escape gives the focus to its field, the popover's to its button.
    anchor.click();
    await settle();
    document.querySelector<HTMLButtonElement>('[role=dialog] [aria-haspopup=listbox]')!.click();
    await settle();
    escape(document.activeElement!);
    await settle();
    expect(document.querySelector('[role=listbox]')).toBeNull();
    expect(document.activeElement).toBe(document.querySelector('[role=dialog] [aria-haspopup=listbox]'));
    escape(document.activeElement!);
    await settle();
    expect(document.querySelector('[role=dialog]')).toBeNull();
    expect(document.activeElement).toBe(anchor);
    // A press outside both closes both.
    anchor.click();
    await settle();
    document.querySelector<HTMLButtonElement>('[role=dialog] [aria-haspopup=listbox]')!.click();
    await settle();
    press(p.canvas);
    await settle();
    expect(document.querySelector('[role=listbox]')).toBeNull();
    expect(document.querySelector('[role=dialog]')).toBeNull();
  });
});

describe('the dismissal rule is its own UI’s (EC-240: only the focused viewer reacts)', () => {
  /** Two viewers on a host page: an overlay open in A; a button in B and one of the host's. */
  function twoViewers() {
    const a = document.createElement('div');
    a.className = 'msui-root';
    const b = document.createElement('div');
    b.className = 'msui-root';
    const inB = document.createElement('button');
    b.append(inB);
    const hostButton = document.createElement('button');
    const native = document.createElement('dialog');
    const inNative = document.createElement('button');
    native.append(inNative);
    a.append(native);
    document.body.append(hostButton, a, b);
    native.setAttribute('open', '');
    const open = state(true);
    const onClose = vi.fn(() => open.set(false));
    const anchor = document.createElement('button');
    a.append(anchor);
    const host = document.createElement('div');
    a.append(host);
    render(
      () => (
        <Show when={open}>
          {() => (
            <Popover anchor={anchor} onClose={onClose} title="Options" column={null}>
              <button type="button">Inside</button>
            </Popover>
          )}
        </Show>
      ),
      host,
    );
    return { inB, hostButton, inNative, onClose, a };
  }

  it('Escape in another viewer, on the host page or in a native dialog is not taken', async () => {
    const t = twoViewers();
    await settle();
    for (const at of [t.inB, t.hostButton, t.inNative]) {
      at.focus();
      escape(at);
    }
    expect(t.onClose).not.toHaveBeenCalled();
    // in its own viewer it is
    const own = document.createElement('button');
    t.a.append(own);
    own.focus();
    escape(own);
    expect(t.onClose).toHaveBeenCalled();
  });

  it('a surface found along the composed path: a dialog around a shadow host keeps the Escape from inside it', async () => {
    const t = fromButton('popover');
    // the key's target is inside the shadow root: the dialog around its host is found only along the composed path
    const dialog = document.createElement('div');
    dialog.setAttribute('role', 'dialog');
    const shadowHost = document.createElement('div');
    dialog.append(shadowHost);
    const inner = document.createElement('button');
    shadowHost.attachShadow({ mode: 'open' }).append(inner);
    document.body.append(dialog);
    t.anchor().click();
    await settle();
    inner.focus();
    escape(inner);
    await settle();
    expect(t.onClose).not.toHaveBeenCalled();
  });
});

describe('a text field in an overlay has the Escape first', () => {
  it('a search with text: Escape empties it, the popover stays; empty: Escape closes it; never mid-composition', async () => {
    const p = page();
    const open = state(true);
    const query = state('');
    let anchor!: HTMLButtonElement;
    render(
      () => (
        <div>
          <button type="button" ref={(e: HTMLButtonElement) => (anchor = e)}>
            Options
          </button>
          <Show when={open}>
            {() => (
              <Popover anchor={anchor} onClose={() => open.set(false)} title="Options">
                <TextInput search aria-label="Search" value={query} onInput={(v) => query.set(v)} />
              </Popover>
            )}
          </Show>
        </div>
      ),
      p.host,
    );
    await settle();
    const field = document.querySelector<HTMLInputElement>('[role=dialog] input')!;
    field.focus();
    field.value = 'occ';
    field.dispatchEvent(new Event('input', { bubbles: true }));
    expect(query.value).toBe('occ');
    // composing: neither the field nor the popover takes it
    field.dispatchEvent(
      new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true, isComposing: true }),
    );
    await settle();
    expect(query.value).toBe('occ');
    expect(document.querySelector('[role=dialog]')).not.toBeNull();
    escape(field);
    await settle();
    expect(query.value).toBe('');
    expect(document.querySelector('[role=dialog]')).not.toBeNull();
    escape(field);
    await settle();
    expect(document.querySelector('[role=dialog]')).toBeNull();
  });
});
