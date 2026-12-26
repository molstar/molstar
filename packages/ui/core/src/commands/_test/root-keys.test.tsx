/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The keys of an app's root (commands §6.7), through its story: two apps on a page, each its own commands, tool, menu and
// drawing; then what a host keeps, and that nothing is left listening.

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { delegateEvents, flush, render } from '../../dom/index.js';
import { countListeners } from '../../testing/gestures.js';
import { RootKeysView } from '../_stories/keys-demo.js';
import { type RootKeyCommands, rootKeys } from '../root-keys.js';

let dispose: () => void;
let first: HTMLElement;
let second: HTMLElement;
beforeEach(() => {
  const c = document.createElement('div');
  document.body.append(c);
  dispose = render(
    () => (
      <>
        <RootKeysView name="First" />
        <RootKeysView name="Second" />
      </>
    ),
    c,
  );
  flush();
  [first, second] = [...c.querySelectorAll<HTMLElement>('[role="group"][aria-label]')];
});
afterEach(() => {
  dispose();
  document.body.innerHTML = '';
});

const settle = async () => {
  await new Promise((r) => setTimeout(r, 0));
  flush();
};
const key = async (target: EventTarget, k: string, init: KeyboardEventInit = {}) => {
  const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, composed: true, ...init });
  target.dispatchEvent(e);
  await settle();
  return e.defaultPrevented;
};
const Mod = { ctrlKey: true };
const press = (el: Element) => {
  const e = new PointerEvent('pointerdown', { bubbles: true, cancelable: true, composed: true });
  el.dispatchEvent(e);
  return e.defaultPrevented;
};
const says = (app: HTMLElement) => app.querySelector('p')!.textContent;
const menu = (app: HTMLElement) => app.querySelector<HTMLElement>('[data-msui-command-menu]');
const drawing = (app: HTMLElement) => app.querySelector('[data-drawing]')!;
const blur = () => (document.activeElement as HTMLElement | null)?.blur();

describe('the focus in the root', () => {
  it('its keys run there, but in a text field what types', async () => {
    first.focus();
    expect(await key(first, 'n')).toBe(true);
    expect(await key(first, 'q')).toBe(false);
    expect(await key(first.querySelector('input')!, 'n')).toBe(false);
    expect([says(first), says(second)]).toEqual([
      'First: counted 1, tool off, refused 0',
      'Second: counted 0, tool off, refused 0',
    ]);
  });

  it('Escape ends the tool, then closes the menu; one that ends a composition too', async () => {
    first.focus();
    for (const init of [{}, { isComposing: true }]) {
      await key(first, 't');
      await key(first, 'k', Mod);
      expect(menu(first)).not.toBeNull();
      expect(await key(first, 'Escape', init)).toBe(true);
      expect(says(first)).toContain('tool off, refused 0');
      expect(menu(first)).not.toBeNull();
      expect(await key(first, 'Escape', init)).toBe(true);
      expect(menu(first)).toBeNull();
    }
    expect(await key(first, 'Escape')).toBe(false);
  });

  it('Escape in the menu is the menu’s: one press closes it alone, the tool stays; the next ends it', async () => {
    first.focus();
    await key(first, 't');
    await key(first, 'k', Mod);
    const field = menu(first)!.querySelector<HTMLElement>('[role="combobox"]')!;
    field.focus();
    expect(await key(field, 'Escape')).toBe(true);
    expect(menu(first)).toBeNull();
    expect(says(first)).toContain('tool on');
    expect(await key(first, 'Escape')).toBe(true);
    expect(says(first)).toContain('tool off, refused 0');
  });

  it('with the menu open its keys are its own; its own key closes it, found by its mark', async () => {
    first.focus();
    await key(first, 'k', Mod);
    menu(first)!.setAttribute('aria-label', 'Hledat');
    expect(await key(first, 'n')).toBe(false);
    blur();
    expect(await key(document.body, 'n')).toBe(false);
    expect(await key(document.body, 'Tab')).toBe(true);
    expect(menu(first)!.contains(document.activeElement)).toBe(true);
    expect(await key(document.activeElement!, 'k', Mod)).toBe(true);
    expect(menu(first)).toBeNull();
  });

  it('a press outside the open menu closes it and is held with its click; one on the content leaves it', async () => {
    first.focus();
    await key(first, 'k', Mod);
    expect(press(drawing(first))).toBe(false);
    expect(menu(first)).not.toBeNull();
    const text = first.querySelector('p')!;
    const clicked = vi.fn();
    text.addEventListener('click', clicked);
    expect(press(text)).toBe(true);
    text.click();
    await settle();
    expect(menu(first)).toBeNull();
    expect(clicked).not.toHaveBeenCalled();
    text.click();
    expect(clicked).toHaveBeenCalledTimes(1);
  });
});

describe('a plain key refused', () => {
  it('is said once a press, the key left, with the focus in the root; from the body it is silent', async () => {
    first.focus();
    expect(await key(first, 'l')).toBe(false);
    await key(first, 'l', { repeat: true });
    expect(says(first)).toContain('refused 1');
    press(first.querySelector('p')!);
    blur();
    expect(await key(document.body, 'l')).toBe(false);
    expect(says(first)).toContain('refused 1');
  });
});

describe('the focus on nothing', () => {
  it('an open menu takes no key of the body once the last press was in another app or in the page', async () => {
    first.focus();
    await key(first, 'k', Mod);
    blur();
    for (const elsewhere of [second.querySelector('p')!, document.body]) {
      press(elsewhere);
      for (const k of ['Escape', 'Tab']) expect(await key(document.body, k), k).toBe(false);
      expect(menu(first)).not.toBeNull();
    }
    press(second.querySelector('p')!);
    expect(await key(document.body, 'k', Mod)).toBe(true);
    expect([!!menu(first), !!menu(second)]).toEqual([true, true]);
    blur();
    expect(await key(document.body, 'Escape')).toBe(true);
    expect([!!menu(first), !!menu(second)]).toEqual([true, false]);
    press(drawing(first));
    expect(await key(document.body, 'Escape')).toBe(true);
    expect(menu(first)).toBeNull();
  });

  it('the keys are the app’s last pressed, not its content’s; stopped before the window', async () => {
    const heard = vi.fn();
    window.addEventListener('keydown', heard);
    expect(await key(document.body, 'n')).toBe(false);
    expect(await key(document.body, 'k', Mod)).toBe(false);
    press(second.querySelector('p')!);
    heard.mockClear();
    expect(await key(document.body, 'n')).toBe(true);
    expect(heard).not.toHaveBeenCalled();
    press(first.querySelector('p')!);
    await key(document.body, 't');
    expect(await key(document.body, 'Escape')).toBe(true);
    expect([says(first), says(second)]).toEqual([
      'First: counted 0, tool off, refused 0',
      'Second: counted 1, tool off, refused 0',
    ]);
    press(drawing(first));
    expect(await key(document.body, 'n')).toBe(false);
    press(document.body);
    expect(await key(document.body, 'n')).toBe(false);
    window.removeEventListener('keydown', heard);
  });

  it('stays the app’s that had it when what had it is removed; none answers at the start, never both', async () => {
    const row = (app: HTMLElement) => {
      const b = document.createElement('button');
      app.append(b);
      b.focus();
      b.remove();
      expect(document.activeElement).toBe(document.body);
    };
    expect(await key(document.body, 'n')).toBe(false);
    row(first);
    expect(await key(document.body, 'n')).toBe(true);
    row(second);
    expect(await key(document.body, 'n')).toBe(true);
    await key(document.body, 't');
    expect(await key(document.body, 'Escape')).toBe(true);
    expect([says(first), says(second)]).toEqual([
      'First: counted 1, tool off, refused 0',
      'Second: counted 1, tool off, refused 0',
    ]);
    row(drawing(first) as HTMLElement);
    expect(await key(document.body, 'n')).toBe(false);
    row(document.body);
    expect(await key(document.body, 'n')).toBe(false);
  });

  it('the menu closed with what opened it gone: its key opens it again, the others run too', async () => {
    const opener = document.createElement('button');
    first.append(opener);
    opener.focus();
    await key(opener, 'k', Mod);
    opener.remove();
    await key(document.activeElement!, 'Escape');
    blur();
    await settle();
    expect(document.activeElement).toBe(document.body);
    expect(await key(document.body, 'n')).toBe(true);
    expect(await key(document.body, 'k', Mod)).toBe(true);
    expect([!!menu(first), !!menu(second)]).toEqual([true, false]);
  });
});

describe('what a host keeps', () => {
  it('is neither run nor prevented, Escape too, wherever the focus is; disposed, nothing listens', () => {
    const root = document.createElement('div');
    delegateEvents(root);
    const count = countListeners();
    document.body.append(root);
    const ran: string[] = [];
    const open = new State(false);
    const commands: RootKeyCommands = {
      get: () => undefined,
      shortcuts: () => [],
      handleKey: (e) => !!ran.push(e.key),
    };
    const keys = rootKeys(root, {
      commands,
      rungs: [{ id: 'tool', active: () => true, run: () => void ran.push('tool') }],
      menu: { open, close: () => open.set(false), command: 'menu' },
      keep: (e) => e.key === 'x' || (e.key === 'Escape' && e.shiftKey),
    });
    const send = (target: EventTarget, k: string, shiftKey = false) => {
      const e = new KeyboardEvent('keydown', { key: k, shiftKey, bubbles: true, cancelable: true });
      target.dispatchEvent(e);
      return e.defaultPrevented;
    };
    press(root);
    for (const target of [root, document.body]) {
      expect(send(target, 'x')).toBe(false);
      expect(send(target, 'Escape', true)).toBe(false);
      expect(send(target, 'y')).toBe(true);
      expect(send(target, 'Escape')).toBe(true);
    }
    expect(ran).toEqual(['y', 'tool', 'y', 'tool']);
    keys.dispose();
    expect(count.count).toBe(0);
    count.stop();
  });
});
