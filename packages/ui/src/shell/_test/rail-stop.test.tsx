/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The rail's Tab stop (shell §4, roving focus): its selected view's button, else its first; it follows the selection,
// and goes back to it when the focus leaves the rail; the arrows as before.

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flush } from '../../dom/index.js';
import { stubPointerCapture } from '../../testing/gestures.js';
import { key, type Mounted, microtasks, mountShell, probeView, stubResizeObserver } from './fixture.js';

beforeAll(() => stubPointerCapture());

let m: Mounted | undefined;
afterEach(() => {
  m?.dispose();
  m = undefined;
  document.body.innerHTML = '';
});

const railViews = () => [
  probeView('home', { place: 'head', order: 0 }),
  probeView('layers', { order: 1 }),
  probeView('inspect', { order: 2 }),
];
const button = (ref: string) => m!.q<HTMLElement>(`nav [data-ref="${ref}"]`)!;
/** The rail's buttons that Tab lands on (`tabindex="0"`), by their view. */
const stops = () =>
  [...m!.root.querySelectorAll<HTMLElement>('nav [data-rail-button]')]
    .filter((b) => b.getAttribute('tabindex') === '0')
    .map((b) => b.dataset.ref ?? b.getAttribute('aria-label'));

describe('the rail’s Tab stop (shell §4)', () => {
  it('is the selected view’s button, not the first', async () => {
    m = mountShell(railViews());
    m.shell.show('layers');
    flush();
    await microtasks();
    expect(button('layers').getAttribute('aria-selected')).toBe('true');
    expect(stops()).toEqual(['layers']);
  });

  it('follows the selection', async () => {
    m = mountShell(railViews());
    m.shell.show('layers');
    flush();
    m.shell.show('inspect');
    flush();
    // the stop written on the selection's change (an attribute the group observes)
    await microtasks();
    expect(stops()).toEqual(['inspect']);
  });

  it('goes back to the selected button once the focus leaves the rail; the arrows move as before', async () => {
    m = mountShell(railViews());
    m.shell.show('layers');
    flush();
    const outside = document.createElement('button');
    document.body.append(outside);
    button('layers').focus();
    key(button('layers'), 'ArrowUp');
    expect(document.activeElement).toBe(button('home'));
    expect(stops()).toEqual(['home']);
    key(button('home'), 'ArrowDown');
    key(button('layers'), 'ArrowDown');
    expect(document.activeElement).toBe(button('inspect'));
    outside.focus();
    await microtasks();
    expect(stops()).toEqual(['layers']);
  });

  it('with no view selected, is the first button', async () => {
    m = mountShell(railViews());
    flush();
    await microtasks();
    expect(m.root.querySelector('nav [aria-selected="true"]')).toBeNull();
    const first = m.root.querySelector<HTMLElement>('nav [data-rail-button]:not([hidden])')!;
    expect(first.getAttribute('tabindex')).toBe('0');
    expect(stops()).toHaveLength(1);
  });

  it('a selected view whose button is under More: More is the stop', async () => {
    const ro = stubResizeObserver();
    m = mountShell([
      probeView('home', { place: 'head', order: 0 }),
      ...['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h'].map((id, i) => probeView(id, { order: i + 1 })),
    ]);
    m.shell.show('h');
    flush();
    ro.resize(m.rail()!, { height: 150 });
    flush();
    await microtasks();
    expect(button('h').hasAttribute('hidden')).toBe(true);
    expect(stops()).toEqual([m.q('nav [data-rail-more]')!.getAttribute('aria-label')]);
  });
});
