/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { openMenu } from '../../components/context-menu/open-menu.js';
import { onCleanup } from '../../dom/index.js';
import { mountUi } from '../mount.js';

// A page's start (styles §9.1).

afterEach(() => {
  document.body.innerHTML = '';
});

const host = (attributes = '') => {
  document.body.innerHTML = `<div class="slot" ${attributes}></div>`;
  return document.body.firstElementChild as HTMLElement;
};
const sheets = () => document.querySelectorAll('[data-msui-styles]').length;

describe('mountUi', () => {
  it('puts the content in the element, its styles, a theme and a ground on it; taken off, all as it was', () => {
    const el = host();
    const gone = vi.fn();
    const before = el.outerHTML;
    const off = mountUi(el, () => {
      onCleanup(gone);
      return <p>Hello</p>;
    });
    expect(el.textContent).toBe('Hello');
    expect([el.dataset.msuiTheme, el.classList.contains('msui-root'), sheets()]).toEqual(['auto', true, 1]);
    expect(el.classList.length).toBe(3);
    off();
    off();
    expect([el.outerHTML, sheets(), gone.mock.calls.length]).toEqual([before, 0, 1]);
  });

  it('takes the theme given, else the one the element has, never one around it', () => {
    const el = host('data-msui-theme="blue"');
    const off = mountUi(el, () => 'a', { theme: 'dark' });
    expect(el.dataset.msuiTheme).toBe('dark');
    off();
    expect(el.dataset.msuiTheme).toBe('blue');
    mountUi(el, () => 'a')();
    expect(el.dataset.msuiTheme).toBe('blue');
  });

  it.each(['first', 'last'])(
    'two on one element, the %s taken off first: the other keeps all, then as it was',
    (which) => {
      const el = host();
      const before = el.outerHTML;
      const a = mountUi(el, () => <i>a</i>, { theme: 'blue' });
      const b = mountUi(el, () => <b>b</b>, { theme: 'dark' });
      expect(el.dataset.msuiTheme).toBe('dark');
      const classes = el.className;
      const [one, other] = which === 'first' ? [a, b] : [b, a];
      one();
      one();
      expect([el.className, el.dataset.msuiTheme, sheets()]).toEqual([classes, which === 'first' ? 'dark' : 'blue', 1]);
      other();
      expect([el.outerHTML, sheets()]).toEqual([before, 0]);
    },
  );

  it('is a root inside another one too: what floats from it is in its theme and tokens', async () => {
    document.body.innerHTML = '<div class="msui-root"><div></div></div>';
    const el = document.body.querySelector('div div') as HTMLElement;
    const off = mountUi(el, () => <button type="button">Menu</button>);
    openMenu({ below: el.querySelector('button')! }, [{ id: 'a', label: 'A', run: () => {} }]);
    expect(el.contains(document.querySelector('[role="menu"]'))).toBe(true);
    off();
    // the menu ends with its anchor, told by the document
    await vi.waitFor(() => expect(document.body.innerHTML).toBe('<div class="msui-root"><div></div></div>'));
  });

  it('shows the tips of what is in it', () => {
    vi.useFakeTimers();
    const el = host();
    const off = mountUi(el, () => <button type="button" data-tip="Says what it does" />);
    const move = (type: string, x: number) =>
      el.querySelector('button')!.dispatchEvent(new MouseEvent(type, { bubbles: true, clientX: x }));
    move('pointermove', 1);
    move('pointerover', 2);
    vi.advanceTimersByTime(1000);
    expect(el.textContent).toContain('Says what it does');
    off();
    expect(el.childNodes.length).toBe(0);
  });

  it('refuses an element that is not in the page: its styles would have nowhere to go', () => {
    expect(() => mountUi(document.createElement('div'), () => 'a')).toThrow(/in the page/);
  });

  it('content that throws leaves the element as it was', () => {
    const el = host();
    const before = el.outerHTML;
    const fail = () => {
      throw new Error('no');
    };
    expect(() => mountUi(el, fail)).toThrow('no');
    expect([el.outerHTML, sheets()]).toEqual([before, 0]);
  });
});
