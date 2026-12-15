/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render, Show } from '../../dom/index.js';
import { StageCard, type StageCardProps } from '../stage-card.js';
import { Stage } from '../stage.js';
import { StageModel } from '../stage-model.js';

// The stage's card (stage §2, The card). Where it lies and what it measures is `stage-card.browser.ts`'s.

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(props: Partial<StageCardProps> = {}, width = 900) {
  const model = new StageModel({ empty: false });
  model.setSize(width, 500);
  const on = new State(true);
  const box = document.createElement('div');
  document.body.append(box);
  const card = () => (
    <StageCard stage={model} title="A title" footer={<button type="button">Next</button>} {...props}>
      The body
    </StageCard>
  );
  disposers.push(
    render(
      () => <Stage model={model} canvas={<div />} canvasLabel="Drawing" lead={<Show when={on}>{card}</Show>} />,
      box,
    ),
    () => model.dispose(),
  );
  flush();
  const el = () => box.querySelector<HTMLElement>('[data-stage-card]')!;
  const button = (name: string) => el().querySelector<HTMLButtonElement>(`button[aria-label="${name}"]`);
  const shown = () =>
    ['The body', 'Next'].map((t) =>
      [...el().querySelectorAll('*')].some((n) => n.textContent === t && !n.closest('[hidden]')),
    );
  return { model, on, box, el, button, shown };
}

describe('StageCard', () => {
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

  it('on a compact stage it is folded until the person says; what they chose stays at any size', () => {
    const { model, button, shown } = mount({}, 400);
    expect(shown()).toEqual([false, false]);
    model.setSize(900, 500);
    flush();
    expect(shown()).toEqual([true, true]);
    model.setSize(400, 500);
    flush();
    button('Unfold')!.click();
    flush();
    expect(shown()).toEqual([true, true]);
  });

  it('the app may keep the choice; without onClose it has no Close', () => {
    const folded = new State<boolean | undefined>(true);
    const { button, shown } = mount({ folded });
    expect([shown(), button('Close')]).toEqual([[false, false], null]);
    button('Unfold')!.click();
    expect(folded.value).toBe(false);
  });

  it('closed with the focus in it, the focus goes to the canvas', async () => {
    const onClose = vi.fn(() => {
      m.on.set(false);
      flush();
    });
    const m = mount({ onClose });
    m.button('Close')!.focus();
    m.button('Close')!.click();
    await Promise.resolve();
    expect(m.el()).toBeNull();
    expect(document.activeElement).toBe(m.box.querySelector('[data-msui-stage-canvas]'));
  });
});
