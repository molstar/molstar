/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A list dragged in Chromium (styles §5, reordering), by hand (`pnpm -C packages/ui/core test:browser`): the line's place,
// the scroll past the ends on both axes, a finger's swipe and its hold, the focus kept. The page is
// `reorder-strip.fixture.tsx` (`openFixture`).

import type { CDPSession, Page } from 'playwright';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';

let fixture: FixturePage;
let page: Page;
let cdp: CDPSession;

beforeAll(async () => {
  fixture = await openFixture('reorder-strip', 'components/reorder/_test/reorder-strip.fixture.tsx', {
    width: 900,
    height: 600,
  });
  page = fixture.page;
  cdp = await page.context().newCDPSession(page);
});
beforeEach(async () => {
  await page.reload();
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const Strip = '.story-strip';
const ids = (list: string) =>
  page.$$eval(`${list} > [data-id]`, (els) => els.map((e) => (e as HTMLElement).dataset.id!));
const rect = (selector: string) =>
  page.$eval(selector, (el) => {
    const r = el.getBoundingClientRect();
    return {
      left: r.left,
      right: r.right,
      top: r.top,
      bottom: r.bottom,
      x: r.left + r.width / 2,
      y: r.top + r.height / 2,
    };
  });
const focused = () => page.evaluate(() => (document.activeElement as HTMLElement | null)?.dataset.id);
const scroll = (selector: string) => page.$eval(selector, (el) => [el.scrollLeft, el.scrollTop]);

describe('a strip dragged by a mouse', () => {
  it('its line is in the middle of the room between two cards, as tall as they are; released, it lands there focused', async () => {
    const a = await rect(`${Strip} > [data-id="c0"]`);
    const c = await rect(`${Strip} > [data-id="c2"]`);
    const b = await rect(`${Strip} > [data-id="c1"]`);
    await page.mouse.move(a.x, a.y);
    await page.mouse.down();
    await page.mouse.move(c.x - 5, c.y, { steps: 4 });
    const line = await page.$eval(`${Strip} > [data-drop]`, (el) => {
      const s = getComputedStyle(el, '::after');
      const r = el.getBoundingClientRect();
      return {
        id: (el as HTMLElement).dataset.id,
        at: r.left + Number.parseFloat(s.left),
        w: s.width,
        h: s.height,
        tall: r.height,
      };
    });
    expect([line.id, line.w]).toEqual(['c2', '2px']);
    expect(line.at + 1).toBeCloseTo((b.right + c.left) / 2, 1);
    expect(Number.parseFloat(line.h)).toBeCloseTo(line.tall, 1);
    await page.mouse.up();
    expect((await ids(Strip)).slice(0, 3)).toEqual(['c1', 'c0', 'c2']);
    expect(await page.$$(`${Strip} > :is([data-drop], [data-dragging])`)).toEqual([]);
  });

  it('held past an end it scrolls there, to the last place; Escape in mid drag moves nothing', async () => {
    const a = await rect(`${Strip} > [data-id="c0"]`);
    const box = await rect(Strip);
    const drag = async () => {
      await page.mouse.move(a.x, a.y);
      await page.mouse.down();
      await page.mouse.move(box.right + 20, a.y, { steps: 4 });
    };
    await drag();
    await page.waitForTimeout(300);
    const [some] = await scroll(Strip);
    expect(some).toBeGreaterThan(80);
    await page.keyboard.press('Escape');
    await page.waitForTimeout(100);
    const [stopped] = await scroll(Strip);
    await page.waitForTimeout(100);
    expect(await scroll(Strip)).toEqual([stopped, 0]);
    await page.mouse.up();
    expect((await ids(Strip))[0]).toBe('c0');
    await page.$eval(Strip, (el) => (el.scrollLeft = 0));
    await page.focus(`${Strip} > [data-id="c0"]`);
    await drag();
    await page.waitForTimeout(1500);
    await page.mouse.up();
    expect((await ids(Strip)).at(-1)).toBe('c0');
    expect(await focused()).toBe('c0');
  });

  it('a click picks a card; Alt and an arrow moves it, focused and in view', async () => {
    const c = await rect(`${Strip} > [data-id="c1"]`);
    await page.mouse.click(c.x, c.y);
    expect(await page.getAttribute(`${Strip} > [data-id="c1"]`, 'aria-pressed')).toBe('true');
    for (let i = 0; i < 7; i++) await page.keyboard.press('Alt+ArrowRight');
    expect((await ids(Strip)).indexOf('c1')).toBe(8);
    expect(await focused()).toBe('c1');
    const at = await rect(`${Strip} > [data-id="c1"]`);
    const box = await rect(Strip);
    expect([at.left >= box.left, at.right <= box.right]).toEqual([true, true]);
  });
});

describe('a list taller than its box', () => {
  it('scrolls under a drag held past its end, both ways', async () => {
    const box = await rect('#tall-scroll');
    const a = await rect('#tall > [data-id="r1"]');
    await page.mouse.move(a.x, a.y);
    await page.mouse.down();
    await page.mouse.move(a.x, box.bottom + 10, { steps: 4 });
    await page.waitForTimeout(400);
    const [, down] = await scroll('#tall-scroll');
    expect(down).toBeGreaterThan(80);
    await page.mouse.move(a.x, box.top - 10, { steps: 4 });
    await page.waitForTimeout(1200);
    expect(await scroll('#tall-scroll')).toEqual([0, 0]);
    await page.mouse.up();
    expect((await ids('#tall')).slice(0, 2)).toEqual(['r1', 'r0']);
  });
});

describe('a finger', () => {
  const touch = (type: 'touchStart' | 'touchMove' | 'touchEnd', x = 0, y = 0) =>
    cdp.send('Input.dispatchTouchEvent', { type, touchPoints: type === 'touchEnd' ? [] : [{ x, y }] });
  const slide = async (from: { x: number; y: number }, dx: number, dy: number) => {
    for (let i = 1; i <= 8; i++) {
      await touch('touchMove', from.x + (dx * i) / 8, from.y + (dy * i) / 8);
      await page.waitForTimeout(16);
    }
  };

  it.each([
    ['the strip', Strip, 'c3', -200, 0],
    ['the list', '#tall-scroll', 'r4', 0, -80],
  ] as const)(
    'moving at once scrolls %s; held first, it drags the item and nothing scrolls',
    async (_, box, id, dx, dy) => {
      await cdp.send('Emulation.setTouchEmulationEnabled', { enabled: true });
      const list = box === Strip ? Strip : '#tall';
      const before = await ids(list);
      let at = await rect(`${list} > [data-id="${id}"]`);
      await touch('touchStart', at.x, at.y);
      await slide(at, dx, dy);
      await touch('touchEnd');
      await page.waitForTimeout(600);
      const [x, y] = await scroll(box);
      expect(dx ? x : y).toBeGreaterThan(40);
      expect(await ids(list)).toEqual(before);
      await page.$eval(box, (el) => el.scrollTo(0, 0));
      at = await rect(`${list} > [data-id="${id}"]`);
      await touch('touchStart', at.x, at.y);
      await page.waitForTimeout(420);
      expect(await page.$$eval(`${list} > [data-dragging]`, (els) => els.length)).toBe(1);
      await slide(at, dx, dy);
      expect(await scroll(box)).toEqual([0, 0]);
      await touch('touchEnd');
      expect((await ids(list)).indexOf(id)).toBeLessThan(before.indexOf(id));
    },
  );
});
