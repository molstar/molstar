/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A reorderable list's grip (styles §5, reordering): the drag handle (`data-grip`) whose arrows move its row a place,
// the focus kept on the moved row's grip, where it went said by the announcer (dom §7).

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { flushAnnouncements } from '../../../dom/announce.js';
import { announcerRegion } from '../../../testing/announcer.js';
import { ReorderGrip } from '../reorder-grip.js';

afterEach(() => {
  document.body.innerHTML = '';
});

describe('ReorderGrip', () => {
  it('a grip, named; ArrowUp and ArrowDown step its row, the focus follows to the row it moved to; an end stays', async () => {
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
    // what was said, by the document's one announcer
    const said = () => {
      flushAnnouncements();
      return announcerRegion()?.textContent ?? '';
    };
    expect(said()).toBe('');
    grip('1').dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    await Promise.resolve();
    expect(steps).toEqual([-1]);
    expect(document.activeElement).toBe(grip('0'));
    // where the row went: the row with id 0 is the first of three
    expect(said()).toBe('1 of 3');
    grip('0').dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    await Promise.resolve();
    expect(steps).toEqual([-1]);
    // an end: nothing moved, nothing said
    expect(said()).toBe('1 of 3');
    grip('0').dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true, cancelable: true }));
    await Promise.resolve();
    expect(said()).toBe('2 of 3');
  });
});
