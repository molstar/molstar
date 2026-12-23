/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What floats in Chromium (popover §1 to §3), by hand (`pnpm -C packages/ui/core test:browser`): a menu, a popover and
// a tip by a button at each corner of the window, in a UI root as it is, at a page zoom of 2, scaled to half and in a
// shadow root: against the button, inside the window. The button moved, scrolled away or removed; no box read while it
// stands. The page is `floating.fixture.tsx`.

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';
import { EdgeRoom } from '../place.js';

const Width = 900;
const Height = 600;
let fixture: FixturePage;
let page: Page;
beforeAll(async () => {
  fixture = await openFixture('floating', 'components/popover/_test/floating.fixture.tsx', {
    width: Width,
    height: Height,
  });
  page = fixture.page;
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  expect(fixture.errors).toEqual([]);
  await fixture?.close();
});

const Roots = ['plain', 'zoom', 'scaled', 'shadow'] as const;
const Kinds = ['menu', 'popover', 'tip'] as const;
const put = (where: (typeof Roots)[number], x: number, y: number) =>
  page.evaluate(([w, a, b]) => window.floats.put(w, a, b), [where, x, y] as const);
const open = (kind: (typeof Kinds)[number]) => page.evaluate((k) => window.floats.open(k), kind);
const boxes = (kind: (typeof Kinds)[number]) => page.evaluate((k) => window.floats.boxes(k), kind);

describe('by its button, inside the window', () => {
  for (const where of Roots)
    for (const kind of Kinds)
      it(`${kind}, ${where}: at each corner and in the middle`, async () => {
        const size = { plain: 20, zoom: 40, scaled: 10, shadow: 20 }[where];
        for (const [x, y] of [
          [0, 0],
          [Width - size, 0],
          [0, Height - size],
          [Width - size, Height - size],
          [400, 250],
        ]) {
          await put(where, x, y);
          await open(kind);
          const { button, floating } = await boxes(kind);
          const said = `${where} ${kind} at ${x}, ${y}: ${JSON.stringify({ button, floating })}`;
          expect(button.left, said).toBeCloseTo(x, 0);
          expect(floating, said).toHaveLength(1);
          const f = floating[0];
          expect(f.left, said).toBeGreaterThanOrEqual(EdgeRoom - 1);
          expect(f.top, said).toBeGreaterThanOrEqual(EdgeRoom - 1);
          expect(f.right, said).toBeLessThanOrEqual(Width - EdgeRoom + 1);
          expect(f.bottom, said).toBeLessThanOrEqual(Height - EdgeRoom + 1);
          // under it, over it near the bottom, a few px clear of it and never over it
          const gap = y > Height / 2 ? button.top - f.bottom : f.top - button.bottom;
          expect(gap, said).toBeGreaterThanOrEqual(1);
          expect(gap, said).toBeLessThanOrEqual(9);
          expect(f.left < button.right && f.right > button.left, said).toBe(true);
          await page.evaluate(() => window.floats.put('plain', 400, 250));
        }
      });

  it('a flyout: beside its menu, on the other side at the window’s edge, at any zoom', async () => {
    for (const where of Roots)
      for (const x of [100, Width - 60]) {
        await put(where, x, 250);
        await open('menu');
        await page.evaluate(() => window.floats.flyout());
        const [menu, flyout] = (await boxes('menu')).floating;
        const said = `${where} at ${x}: ${JSON.stringify({ menu, flyout })}`;
        const gap = x === 100 ? flyout.left - menu.right : menu.left - flyout.right;
        expect(gap, said).toBeGreaterThanOrEqual(1);
        expect(gap, said).toBeLessThanOrEqual(3.5);
        // it goes with the menu, whatever moved that
        await page.evaluate(() => window.floats.move(-40, 30));
        const moved = (await boxes('menu')).floating;
        expect(moved[0].top - menu.top, said).toBeCloseTo(30, 0);
        expect(moved[1].left - flyout.left, said).toBeCloseTo(moved[0].left - menu.left, 0);
      }
  });
});

describe('with its button', () => {
  it('no box is read while nothing moves', async () => {
    for (const kind of Kinds) {
      await put('plain', 400, 250);
      await open(kind);
      expect(await page.evaluate(() => window.floats.still(60)), kind).toBe(0);
    }
  });

  it('moved with no event it follows', async () => {
    for (const where of Roots) {
      // clear of the window's edge at a zoom of 2, where it is 560 wide
      await put(where, 250, 150);
      await open('popover');
      const a = await boxes('popover');
      await page.evaluate(() => window.floats.move(-60, 40));
      const b = await boxes('popover');
      expect(b.floating[0].left - a.floating[0].left, where).toBeCloseTo(-60, 0);
      expect(b.floating[0].top - a.floating[0].top, where).toBeCloseTo(40, 0);
    }
  });

  it('scrolled out of its scroller: a popover is not drawn, keeps the focus and is back with it; a menu closes, the focus back', async () => {
    await put('plain', 400, 250);
    await page.evaluate(() => window.floats.scrolls());
    await open('popover');
    await page.evaluate(() => window.floats.scroll(100));
    expect((await boxes('popover')).floating).toHaveLength(0);
    expect(await page.evaluate(() => window.floats.focus())).toBe('Name');
    // nothing of it is there to press
    expect(await page.evaluate(() => !!document.elementFromPoint(405, 285)?.closest('[popover]'))).toBe(false);
    await page.evaluate(() => window.floats.scroll(0));
    expect((await boxes('popover')).floating).toHaveLength(1);
    expect(await page.evaluate(() => window.floats.focus())).toBe('Name');
    // its button not drawn: the same, and back in its place
    const before = (await boxes('popover')).floating;
    await page.evaluate(() => window.floats.drawn(false));
    expect((await boxes('popover')).floating).toHaveLength(0);
    await page.evaluate(() => window.floats.drawn(true));
    expect((await boxes('popover')).floating).toEqual(before);
    await put('plain', 400, 250);
    await page.evaluate(() => window.floats.scrolls());
    await open('menu');
    expect(await page.evaluate(() => window.floats.expanded())).toBe('true');
    await page.evaluate(() => window.floats.scroll(100));
    expect((await boxes('menu')).floating).toHaveLength(0);
    expect(await page.evaluate(() => [window.floats.focus(), window.floats.expanded()])).toEqual(['button', null]);
    await page.evaluate(() => window.floats.scroll(0));
  });

  it('removed, what floats from it goes, the focus to what held it', async () => {
    for (const where of Roots)
      for (const kind of Kinds) {
        await put(where, 400, 250);
        await open(kind);
        if (kind !== 'tip') expect(await page.evaluate(() => window.floats.focus()), kind).not.toBe('button');
        await page.evaluate(() => window.floats.remove());
        expect((await boxes(kind)).floating, `${where} ${kind}`).toHaveLength(0);
        if (kind !== 'tip')
          expect(await page.evaluate(() => window.floats.focus()), `${where} ${kind}`).toBe('scroller');
        await page.evaluate(() => window.floats.restore());
      }
  });

  it('Escape closes it, the focus back on its button', async () => {
    for (const where of Roots)
      for (const kind of ['menu', 'popover'] as const) {
        await put(where, 400, 250);
        await open(kind);
        await page.keyboard.press('Escape');
        expect((await boxes(kind)).floating, `${where} ${kind}`).toHaveLength(0);
        expect(await page.evaluate(() => window.floats.focus()), `${where} ${kind}`).toBe('button');
      }
  });
});
