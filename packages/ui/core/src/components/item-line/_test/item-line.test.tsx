/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { type ItemLineProps, ItemLine, type LineItem } from '../item-line.js';

// A line of items on its own (item-line §1): no block, no name, its menu at the end; items that name commands. A stage's
// line, with blocks: `stage/_test/toolbar-line*.test.tsx`.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false }));
});

let disposers: (() => void)[] = [];
afterEach(() => {
  for (const d of disposers) d();
  disposers = [];
  document.body.innerHTML = '';
});

function mount(props: ItemLineProps) {
  const container = document.createElement('div');
  document.body.append(container);
  disposers.push(render(() => <ItemLine {...props} />, container));
  flush();
  const shown = () =>
    [...container.querySelectorAll('button')]
      .filter((b) => !b.closest('[hidden]'))
      .map((b) => b.getAttribute('aria-label'));
  return { container, shown };
}

const item = (id: string, priority: number, more: Partial<LineItem> = {}): LineItem =>
  ({ id, icon: 'plus', label: id, priority, run: () => {}, ...more }) as LineItem;

describe('a line of items', () => {
  it('items with no block yield by their priority alone, whatever their order, into the one menu at the end', () => {
    const width = new State(200);
    const { shown } = mount({ flat: true, width, items: [item('a', 1), item('b', 3), item('c', 2)] });
    expect(shown()).toEqual(['a', 'b', 'c']);
    // three buttons take 84; two, a gap and the menu 92
    width.set(83);
    flush();
    expect(shown()).toEqual(['b', '2 more']);
    width.set(92);
    flush();
    expect(shown()).toEqual(['a', 'b', 'c']);
    width.set(20);
    flush();
    expect(shown()).toEqual(['3 more']);
  });

  it('an item without a menu form never leaves the line; the line has no menu with nothing in it', () => {
    const { shown } = mount({ flat: true, width: new State(20), items: [item('a', 0, { forms: ['full', 'icon'] })] });
    expect(shown()).toEqual(['a']);
  });

  it('an item is an action: one that names a command has its words from it and runs it', () => {
    const run = vi.fn();
    const source = {
      resolve: () => ({ label: 'Save the file', run }),
      follow: (_: unknown, fn: (now: { label: string; run(): void }) => void) => {
        fn({ label: 'Save the file', run });
        return () => {};
      },
    };
    const { container, shown } = mount({ source, items: [{ id: 'save', command: 'app.save' }] });
    expect(shown()).toEqual(['Save the file']);
    container.querySelector('button')!.click();
    expect(run).toHaveBeenCalledTimes(1);
  });

  it('content without a width told is measured as it is drawn, and gone takes no room', () => {
    const sizes: { el: Element; fn: ResizeObserverCallback }[] = [];
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(readonly fn: ResizeObserverCallback) {}
        observe(el: Element) {
          sizes.push({ el, fn: this.fn });
        }
        unobserve() {}
        disconnect() {}
      },
    );
    const visible = new State(true);
    const { container, shown } = mount({
      flat: true,
      width: new State(100),
      items: [item('a', 1), { id: 'words', visible, view: () => <i>words</i> }],
    });
    expect(shown()).toEqual(['a']);
    const words = container.querySelector('[data-line-item="words"]')!;
    const at = sizes.find((s) => s.el === words)!;
    at.fn([{ target: words, contentRect: { width: 90, height: 20 } } as unknown as ResizeObserverEntry], {} as never);
    flush();
    expect(shown()).toEqual(['1 more']);
    visible.set(false);
    flush();
    expect(shown()).toEqual(['a']);
  });
});
