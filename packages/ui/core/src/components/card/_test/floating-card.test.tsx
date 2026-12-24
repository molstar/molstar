/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render, Show } from '../../../dom/index.js';
import { FloatingCard, type FloatingCardProps } from '../floating-card.js';

// The card with no shell and no stage around it (card). Where it lies is `floating-card.browser.ts`'s.

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(props: Partial<FloatingCardProps> = {}) {
  const on = new State(true);
  const box = document.createElement('div');
  box.tabIndex = -1;
  document.body.append(box);
  const card = () => (
    <FloatingCard title="A title" footer={<button type="button">Next</button>} {...props}>
      The body
    </FloatingCard>
  );
  disposers.push(render(() => <Show when={on}>{card}</Show>, box));
  flush();
  const el = () => box.querySelector<HTMLElement>('[data-msui-card]')!;
  const button = (name: string) => el().querySelector<HTMLButtonElement>(`button[aria-label="${name}"]`);
  const shown = () =>
    ['The body', 'Next'].map((t) =>
      [...el().querySelectorAll('*')].some((n) => n.textContent === t && !n.closest('[hidden]')),
    );
  const off = vi.fn(() => {
    on.set(false);
    flush();
  });
  return { on, off, box, el, button, shown };
}
const escape = (at: Element) => {
  const e = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
  at.dispatchEvent(e);
  return e;
};

describe('FloatingCard', () => {
  it('is a region named by its title; folded, its title alone, and its button says so', () => {
    const { el, button, shown } = mount();
    const title = document.getElementById(el().getAttribute('aria-labelledby')!);
    expect(title?.textContent).toBe('A title');
    expect([shown(), button('Fold')!.getAttribute('aria-expanded')]).toEqual([[true, true], 'true']);
    expect(document.getElementById(button('Fold')!.getAttribute('aria-controls')!)?.textContent).toBe('The body');
    button('Fold')!.click();
    flush();
    expect([shown(), button('Unfold')!.getAttribute('aria-expanded')]).toEqual([[false, false], 'false']);
  });

  it('has no Fold where the app gives it none, and stays open', () => {
    const { button, shown } = mount({ folds: false, startsFolded: true });
    expect([button('Fold'), button('Unfold'), shown()]).toEqual([null, null, [true, true]]);
  });

  it('starts as it is told until the person says; what they chose stays', () => {
    const startsFolded = new State(true);
    const { button, shown } = mount({ startsFolded });
    expect(shown()).toEqual([false, false]);
    startsFolded.set(false);
    flush();
    expect(shown()).toEqual([true, true]);
    startsFolded.set(true);
    flush();
    button('Unfold')!.click();
    flush();
    expect(shown()).toEqual([true, true]);
  });

  it('the app may keep the choice; without onClose it has no Close, and Escape is not its', () => {
    const folded = new State<boolean | undefined>(true);
    const { button, shown } = mount({ folded });
    expect([shown(), button('Close')]).toEqual([[false, false], null]);
    button('Unfold')!.click();
    expect(folded.value).toBe(false);
    expect(escape(button('Fold')!).defaultPrevented).toBe(false);
  });

  it('closed with the focus in it, by its button or Escape: the focus to what takes it around the card', async () => {
    for (const how of ['press', 'escape']) {
      const m = mount({ onClose: () => m.off() });
      const close = m.button('Close')!;
      close.focus();
      if (how === 'press') close.click();
      else expect(escape(close).defaultPrevented).toBe(true);
      await Promise.resolve();
      expect(m.off, how).toHaveBeenCalledOnce();
      expect(m.el(), how).toBeNull();
      expect(document.activeElement, how).toBe(m.box);
    }
  });

  it('Escape with the focus elsewhere is the app’s, as a window’s is (card §3)', () => {
    const m = mount({ onClose: () => m.off() });
    m.box.focus();
    expect(escape(m.box).defaultPrevented).toBe(false);
    expect(m.off).not.toHaveBeenCalled();
  });

  it('with `at` it lies in a room over the box it is in; its size is its own', () => {
    const { box, el } = mount({ at: 'bottom-right', width: 300, height: '50%' });
    expect(box.querySelector('[data-at]')!.getAttribute('data-at')).toBe('bottom-right');
    expect(['w', 'h'].map((k) => el().style.getPropertyValue(`--msui-card-${k}`))).toEqual(['300px', '50%']);
  });
});
