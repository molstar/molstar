/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A reorderable list's grip (styles §5, reordering): the drag handle (`data-grip`) whose arrows move its row a place,
// the focus kept on the moved row's grip.

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { ReorderGrip } from '../reorder-grip.js';

afterEach(() => {
  document.body.innerHTML = '';
});

describe('ReorderGrip', () => {
  it('a grip, named; ArrowUp and ArrowDown step its row, the focus follows to the row it moved to; an end stays', async () => {
    // another file's lists may have made the region: start without it
    document.querySelector('[data-reorder-live]')?.remove();
    const box = document.createElement('div');
    document.body.append(box);
    const steps: number[] = [];
    render(
      () => (
        <div>
          {['0', '1', '2'].map((id) => (
            <div data-id={id}>
              <ReorderGrip
                label={`Move ${id}`}
                onStep={(delta) => {
                  const to = Number(id) + delta;
                  if (to < 0 || to > 2) return false;
                  steps.push(delta);
                  return String(to);
                }}
              />
            </div>
          ))}
        </div>
      ),
      box,
    );
    flush();
    const grip = (id: string) => box.querySelector<HTMLElement>(`[data-id="${id}"] [data-grip]`)!;
    expect(grip('1').getAttribute('aria-label')).toBe('Move 1');
    expect(grip('1').tagName).toBe('BUTTON');
    // its keys, said to assistive tech
    expect(grip('1').getAttribute('aria-keyshortcuts')).toBe('ArrowUp ArrowDown');
    const live = document.querySelector<HTMLElement>('[data-reorder-live]')!;
    expect(live.getAttribute('role')).toBe('status');
    expect(live.getAttribute('aria-live')).toBe('polite');
    expect(live.textContent).toBe('');
    grip('1').dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    await Promise.resolve();
    expect(steps).toEqual([-1]);
    expect(document.activeElement).toBe(grip('0'));
    // where the row went: the row with id 0 is the first of three
    expect(live.textContent).toBe('1 of 3');
    grip('0').dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    await Promise.resolve();
    expect(steps).toEqual([-1]);
    // an end: nothing moved, nothing said
    expect(live.textContent).toBe('1 of 3');
    grip('0').dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true, cancelable: true }));
    await Promise.resolve();
    expect(live.textContent).toBe('2 of 3');
  });
});
