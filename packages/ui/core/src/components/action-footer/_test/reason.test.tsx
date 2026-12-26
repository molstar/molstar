/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A disabled action says why (its tooltip on hover and focus, its accessible description); a footer with no apply
// action.

import { derive } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { ActionFooter } from '../action-footer.js';
import { hover } from '../../../testing/gestures.js';

beforeEach(() => {
  vi.useFakeTimers();
});
const disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers.splice(0)) d();
  vi.useRealTimers();
  document.body.innerHTML = '';
});

function mount(node: () => Node) {
  const host = document.createElement('div');
  document.body.append(host);
  disposers.push(
    render(() => {
      installTooltips(host);
      return node();
    }, host),
  );
  flush();
  const tip = () => host.querySelector<HTMLElement>('[role="tooltip"]')!;
  const apply = () => host.querySelector<HTMLButtonElement>('button:last-of-type')!;
  return { host, tip, apply };
}

describe('the second action while the first is busy', () => {
  it('works still; its own reason alone disables it', () => {
    const onApply = vi.fn();
    const copy = vi.fn();
    const why = state<string | undefined>(undefined);
    const t = mount(() => (
      <div>
        <ActionFooter
          action={{ label: 'Render', run: onApply }}
          busy
          secondary={{ label: 'Copy', run: copy, reason: why }}
        />
      </div>
    ));
    const [second, first] = t.host.querySelectorAll('button');
    expect(first.getAttribute('aria-disabled')).toBe('true');
    expect(second.disabled).toBe(false);
    second.click();
    first.click();
    expect(copy).toHaveBeenCalledTimes(1);
    expect(onApply).not.toHaveBeenCalled();
    why.set('Nothing to copy yet');
    flush();
    expect(second.getAttribute('aria-disabled')).toBe('true');
    second.click();
    expect(copy).toHaveBeenCalledTimes(1);
  });
});

describe('the disabled reason', () => {
  it('a disabled action with a reason stays focusable, says why on hover and on focus, and does not apply', async () => {
    const onApply = vi.fn();
    const empty = state(true);
    const t = mount(() => (
      <div>
        <ActionFooter
          action={{
            label: 'Apply',
            reason: derive(empty, (e) => (e ? 'Select something first.' : undefined)),
            run: onApply,
          }}
          title="Color the selection"
        />
      </div>
    ));
    const button = t.host.querySelector<HTMLButtonElement>('button')!;
    expect(button.disabled).toBe(false);
    expect(button.getAttribute('aria-disabled')).toBe('true');
    const described = document.getElementById(button.getAttribute('aria-describedby')!);
    expect(described?.textContent).toBe('Select something first.');
    // Hover: the reason in its tooltip.
    hover(button);
    vi.advanceTimersByTime(400);
    expect(t.tip().hidden).toBe(false);
    expect(t.tip().textContent).toBe('Select something first.');
    button.dispatchEvent(new PointerEvent('pointerout', { bubbles: true }));
    expect(t.tip().hidden).toBe(true);
    // Focus from the keyboard: the same (jsdom has no :focus-visible; the button matches it here).
    const matches = button.matches.bind(button);
    button.matches = ((s: string) => (s === ':focus-visible' ? true : matches(s))) as typeof button.matches;
    button.focus();
    expect(document.activeElement).toBe(button);
    expect(t.tip().hidden).toBe(false);
    expect(t.tip().textContent).toBe('Select something first.');
    button.blur();
    // A press does nothing.
    button.click();
    expect(onApply).not.toHaveBeenCalled();
    // Possible again: no reason, its own tooltip, it applies.
    empty.set(false);
    flush();
    expect(button.getAttribute('aria-disabled')).toBeNull();
    expect(button.getAttribute('aria-describedby')).toBeNull();
    expect(button.getAttribute('data-tip')).toBe('Color the selection');
    button.click();
    expect(onApply).toHaveBeenCalledOnce();
  });

  it('busy, it is inert, keeps the focus and says no reason; idle again, its reason is back', () => {
    const busy = state(true);
    const t = mount(() => (
      <div>
        <ActionFooter action={{ label: 'Download', reason: 'Nothing to export.', run: () => {} }} busy={busy} />
      </div>
    ));
    const button = t.host.querySelector<HTMLButtonElement>('button')!;
    // Busy: it runs; no reason is said.
    button.focus();
    expect(document.activeElement).toBe(button);
    expect([button.disabled, button.getAttribute('aria-disabled'), button.getAttribute('aria-busy')]).toEqual([
      false,
      'true',
      'true',
    ]);
    expect(button.getAttribute('aria-describedby')).toBeNull();
    busy.set(false);
    flush();
    expect(button.disabled).toBe(false);
    expect(button.getAttribute('aria-disabled')).toBe('true');
  });

  it('a footer with no apply action: set defaults and its info only; Enter in its block applies nothing', async () => {
    const reset = vi.fn();
    const t = mount(() => (
      <div>
        <input type="text" class="id" />
        <ActionFooter onReset={reset} info="Applied as you edit" />
      </div>
    ));
    const buttons = [...t.host.querySelectorAll('button')];
    expect(buttons.map((b) => b.getAttribute('aria-label'))).toEqual(['Set defaults']);
    expect(t.host.textContent).toContain('Applied as you edit');
    await vi.advanceTimersByTimeAsync(0);
    const e = new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true });
    t.host.querySelector('.id')!.dispatchEvent(e);
    expect(e.defaultPrevented).toBe(false);
    buttons[0].click();
    expect(reset).toHaveBeenCalledOnce();
  });

  it('a secondary action with a reason (Clear all with nothing to clear): aria-disabled, says why, a press does nothing', () => {
    const why = state<string | undefined>('Nothing to clear');
    let cleared = 0;
    const host = document.createElement('div');
    document.body.append(host);
    disposers.push(
      render(() => <ActionFooter secondary={{ label: 'Clear all', run: () => cleared++, reason: why }} />, host),
    );
    flush();
    const button = host.querySelector<HTMLButtonElement>('button')!;
    expect(button.getAttribute('aria-disabled')).toBe('true');
    expect(button.getAttribute('aria-description')).toBe('Nothing to clear');
    button.click();
    expect(cleared).toBe(0);
    why.set(undefined);
    flush();
    expect(button.getAttribute('aria-disabled')).toBeNull();
    button.click();
    expect(cleared).toBe(1);
  });
});
