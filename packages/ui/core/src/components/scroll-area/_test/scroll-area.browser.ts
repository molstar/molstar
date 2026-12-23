/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one bar as Chromium lays it out (styles §8.4), by hand (`pnpm -C packages/ui/core test:browser`): it never lies
// over text, wherever it is, in either direction, and code in a page leaves the wheel to the page. The page is
// `scroll-area.fixture.tsx`.

import { afterAll, beforeAll, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';
import type { Scrolled } from './scroll-area.fixture.js';

let fixture: FixturePage;
beforeAll(async () => {
  fixture = await openFixture('scroll-area', 'components/scroll-area/_test/scroll-area.fixture.tsx', {
    width: 500,
    height: 300,
  });
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const settled = () =>
  fixture.page.evaluate(() => new Promise((d) => requestAnimationFrame(() => requestAnimationFrame(d))));
const show = async (what: Scrolled, dir: 'ltr' | 'rtl') => {
  await fixture.page.evaluate(
    ([what, dir]) => (window as unknown as { show(what: string, dir: string): void }).show(what, dir),
    [what, dir] as const,
  );
  await settled();
  await settled();
};

/** The areas that scroll now: how many, the words each one's bar lies over at its start and its end. */
const covered = () =>
  fixture.page.evaluate(() => {
    const over: string[] = [];
    const areas = [...document.querySelectorAll('[data-overflow-y], [data-overflow-x]')];
    for (const area of areas) {
      const view = area.firstElementChild as HTMLElement;
      for (const end of [0, 1e6]) {
        view.scrollTo(end, end);
        const all = view.getBoundingClientRect();
        for (const bar of area.querySelectorAll(':scope > [data-orientation]')) {
          const b = bar.getBoundingClientRect();
          if (!b.width) continue;
          const texts = document.createTreeWalker(view, NodeFilter.SHOW_TEXT);
          while (texts.nextNode()) {
            const range = document.createRange();
            range.selectNodeContents(texts.currentNode);
            // a cut text's letters past its box are not drawn
            const own = texts.currentNode.parentElement!.closest('[data-words]')?.getBoundingClientRect() ?? all;
            const box = {
              left: Math.max(all.left, own.left),
              right: Math.min(all.right, own.right),
              top: all.top,
              bottom: all.bottom,
            };
            for (const r of range.getClientRects()) {
              const w = Math.min(r.right, b.right, box.right) - Math.max(r.left, b.left, box.left);
              const h = Math.min(r.bottom, b.bottom, box.bottom) - Math.max(r.top, b.top, box.top);
              if (w > 0.5 && h > 0.5) over.push(`${texts.currentNode.textContent} ${w}x${h}`);
            }
          }
        }
      }
    }
    return { areas: areas.length, over };
  });

const Shown: [Scrolled, number][] = [
  ['menu', 1],
  ['popover', 1],
  ['menu popover', 1],
  ['legend', 1],
  ['text', 2],
];
for (const dir of ['ltr', 'rtl'] as const)
  it.each(Shown)(`%s, ${dir}: its bar lies over no word`, async (what, areas) => {
    await show(what, dir);
    expect(await covered()).toEqual({ areas, over: [] });
  });

it('the wheel over code in a page is the page’s', async () => {
  await show('text', 'ltr');
  const { page } = fixture;
  await page.evaluate(() => scrollTo(0, 0));
  const pre = (await page.locator('pre').boundingBox())!;
  await page.mouse.move(pre.x + 20, pre.y + 10);
  await page.mouse.wheel(0, 100);
  await expect.poll(() => page.evaluate(() => scrollY)).toBeGreaterThan(50);
});

it.each(['menu', 'popover', 'menu popover'] as const)(
  '%s: past its round corner the pointer is on what is under it',
  async (what) => {
    // the page back at its start first: a scroll closes a menu
    await fixture.page.evaluate(() => scrollTo(0, 0));
    await settled();
    await show(what, 'ltr');
    const hit = await fixture.page.evaluate(async () => {
      const surface = document.querySelector('[data-overflow-y]')!.parentElement!;
      // once it has come in
      await Promise.all(surface.getAnimations().map((a) => a.finished));
      const { left, top } = surface.getBoundingClientRect();
      const on = (d: number) => surface.contains(document.elementFromPoint(left + d, top + d));
      return { corner: on(0.5), inside: on(6) };
    });
    expect(hit).toEqual({ corner: false, inside: true });
  },
);
