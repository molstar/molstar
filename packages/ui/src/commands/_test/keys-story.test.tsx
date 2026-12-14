/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { ContextsView, keysDemo, LadderView } from '../_stories/keys-demo.js';

// The keys story plays through the real manager and ladder: contexts sharing Space, Help's one row, three rungs.

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});

const key = (target: EventTarget, k: string, repeat = false) => {
  const e = new KeyboardEvent('keydown', { key: k, repeat, bubbles: true, cancelable: true });
  target.dispatchEvent(e);
  return e;
};

function mount(view: () => Node) {
  const c = document.createElement('div');
  document.body.append(c);
  dispose = render(view as never, c);
  flush();
  return c;
}

const button = (c: HTMLElement, label: string) =>
  [...c.querySelectorAll('button')].find((b) => b.textContent === label) as HTMLButtonElement;

describe('the keys story', () => {
  it('Space runs the last context entered, Help lists it once', async () => {
    const demo = keysDemo();
    const c = mount(() => <ContextsView demo={demo} />);
    const pad = c.querySelector('[aria-label="Key pad"]') as HTMLElement;
    button(c, 'Recording').click();
    button(c, 'Editing').click();
    expect(key(pad, ' ').defaultPrevented).toBe(true);
    await new Promise((r) => setTimeout(r, 0));
    flush();
    expect(c.querySelector('[aria-label="Log"]')?.textContent).toContain('Toggle the item (done)');
    // Recording's → without a take: refused, the key left
    expect(key(pad, 'ArrowRight').defaultPrevented).toBe(false);
    expect(c.textContent).toContain('Play · in Recording: Mark the take · in Editing: Toggle the item');
    expect(c.textContent).toContain('On while a take is being made');
  });

  it('↑ held nudges again once its run before ended; Space held runs once', async () => {
    vi.useFakeTimers();
    const c = mount(() => <ContextsView demo={keysDemo()} />);
    const pad = c.querySelector('[aria-label="Key pad"]') as HTMLElement;
    for (let i = 0; i < 4; i++) {
      expect(key(pad, 'ArrowUp', i > 0).defaultPrevented).toBe(true);
      await vi.advanceTimersByTimeAsync(80);
    }
    flush();
    expect(c.textContent).toContain('Nudged up: 2');
    expect(key(pad, ' ', true).defaultPrevented).toBe(false);
    vi.useRealTimers();
  });

  it('the ladder runs and lights the first active rung', () => {
    const c = mount(() => LadderView());
    const root = c.querySelector('[aria-label="Escape ladder"]') as HTMLElement;
    button(c, 'Tool').click();
    button(c, 'Selection').click();
    key(root, 'Escape');
    flush();
    expect(c.querySelector('[data-rung="tool"]')?.getAttribute('data-lit')).toBe('true');
    expect(c.querySelector('[role="status"]')?.textContent).toBe('Escape ran: Tool');
  });
});
