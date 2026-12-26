/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, expect, it } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { stubResizeObserver } from '../../../shell/_test/fixture.js';
import { ScaleBar } from '../scale-bar.js';

let stop = () => {};
afterEach(() => {
  stop();
  document.body.innerHTML = '';
});

function mounted(per: number | undefined) {
  const sizes = stubResizeObserver();
  const perPixel = new State(per);
  let formatted = 0;
  const container = document.createElement('div');
  document.body.append(container);
  stop = render(() => <ScaleBar perPixel={perPixel} format={(v) => (formatted++, `${v} m`)} />, container);
  flush();
  const root = container.firstElementChild as HTMLElement;
  const bar = root.firstElementChild as HTMLElement;
  const line = bar.lastElementChild as HTMLElement;
  return { sizes, perPixel, root, bar, line, formatted: () => formatted };
}

it('is as long as it says, in a width that never changes, and read as an image', () => {
  const { perPixel, root, bar, line } = mounted(0.1);
  expect([bar.textContent, line.style.inlineSize, root.style.inlineSize]).toEqual(['10 m', '100px', '120px']);
  expect([bar.getAttribute('role'), bar.getAttribute('aria-label')]).toEqual(['img', 'Scale 10 m']);
  perPixel.set(0.02);
  flush();
  expect([bar.textContent, line.style.inlineSize, root.style.inlineSize]).toEqual(['2 m', '100px', '120px']);
});

it('writes to the page only what changed: nothing for a move too small to see, the line alone within a length', async () => {
  const { perPixel, root, formatted } = mounted(0.1);
  const seen: MutationRecord[] = [];
  const observer = new MutationObserver((r) => seen.push(...r));
  observer.observe(root, { attributes: true, childList: true, characterData: true, subtree: true });
  const records = async () => {
    flush();
    await Promise.resolve();
    seen.push(...observer.takeRecords());
    return seen.splice(0).map((r) => `${r.type} ${r.attributeName}`);
  };
  perPixel.set(0.1001);
  expect(await records()).toEqual([]);
  perPixel.set(0.11);
  expect(await records()).toEqual(['attributes style']);
  expect(formatted()).toBe(1);
  observer.disconnect();
});

it('with nothing to measure it takes no room; back, it is drawn as before', () => {
  const { sizes, perPixel, root, bar } = mounted(undefined);
  expect(root.hidden).toBe(true);
  // a hidden element is told as 0 wide
  sizes.resize(root, { width: 0, height: 0 });
  perPixel.set(0.1);
  flush();
  expect([root.hidden, bar.hidden, bar.textContent]).toEqual([false, false, '10 m']);
});

it('in less room than its least it is not drawn, and is again with more', () => {
  const { sizes, root, bar } = mounted(0.1);
  sizes.resize(root, { width: 50, height: 21 });
  flush();
  expect([root.hidden, bar.hidden]).toEqual([false, true]);
  sizes.resize(root, { width: 70, height: 21 });
  flush();
  expect([bar.hidden, bar.textContent]).toEqual([false, '5 m']);
});
