/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Menu aim in Chromium (context-menu §2), by hand (`pnpm -C packages/ui/core test:browser`): in a stage's folded toolbar (its
// menu above its button in the window's corner, its submenus on the side with room) and in a context menu at a point, a
// diagonal pointer path from a row to its flyout across the rows between keeps the flyout and reaches its row; a stop on
// a row between switches after `AimStopMs`; a straight move down the menu switches at once. The page is
// `menu-aim.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';
import { AimStopMs } from '../menu-level.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('menu-aim', 'components/context-menu/_test/menu-aim.fixture.tsx');
  page = fixture.page;
  const ready = await page.evaluate(() => window.menus.ready());
  expect(fixture.errors).toEqual([]);
  expect(ready).toBe(true);
});

afterAll(async () => {
  await fixture?.close();
});

type Box = { x: number; y: number; width: number; height: number };
const center = (b: Box) => ({ x: b.x + b.width / 2, y: b.y + b.height / 2 });
const row = async (label: string) => {
  const b = await page.evaluate((l) => window.menus.row(l), label);
  if (!b) throw new Error(`no row "${label}"`);
  return b;
};
const flyouts = () => page.evaluate(() => window.menus.flyouts().map((f) => f.label));
const frames = async (n = 2) => {
  for (let i = 0; i < n; i++) await page.evaluate(() => window.menus.frame());
};
const wait = (ms: number) => new Promise((done) => setTimeout(done, ms));

/** A pointer path from where it is to `to` in `steps` moves, traced: the rows crossed and the flyouts at each move. */
async function path(to: { x: number; y: number }, steps: number) {
  await page.evaluate(() => window.menus.track());
  const t0 = Date.now();
  await page.mouse.move(to.x, to.y, { steps });
  const ms = Date.now() - t0;
  const trace = await page.evaluate(() => window.menus.trace());
  const crossed = [...new Set(trace.map((s) => s.over).filter((o): o is string => !!o))];
  return { trace, crossed, ms };
}

/** Polls until `test` holds (or `limit` ms pass): how long it took, ms. */
async function until(test: () => Promise<boolean>, limit = 1000): Promise<number> {
  const t0 = Date.now();
  while (!(await test())) {
    if (Date.now() - t0 > limit) return Number.POSITIVE_INFINITY;
    await wait(5);
  }
  return Date.now() - t0;
}

/** The folded toolbar's menu open by hover, the pointer resting on "Reset the camera" (its flyout open at once). */
async function openFolded() {
  await page.evaluate(() => window.menus.closeAll());
  await page.mouse.move(5, 5);
  const button = await page.evaluate(() => window.menus.button());
  await page.mouse.move(center(button).x, center(button).y, { steps: 4 });
  await frames();
  const reset = await row('Reset the camera');
  // up from the button over Orient (its flyout opens on the way, and is aimed at as the pointer rises): resting on
  // Reset, Reset takes over after the stop
  await page.mouse.move(center(reset).x, center(reset).y, { steps: 4 });
  await until(async () => (await flyouts()).join() === 'Reset the camera');
  expect(await flyouts()).toEqual(['Reset the camera']);
  return reset;
}

/** The context menu open at a point, the pointer resting on "Color" past the rest (its flyout open). */
async function openContext() {
  await page.evaluate(() => window.menus.closeAll());
  await page.mouse.move(60, 60);
  await page.evaluate(() => window.menus.openContext(80, 80));
  await frames();
  const color = await row('Color');
  await page.mouse.move(center(color).x, center(color).y, { steps: 4 });
  await until(async () => (await flyouts()).length === 1);
  expect(await flyouts()).toEqual(['Color']);
  return color;
}

describe('menu aim in Chromium', () => {
  const cases = [
    {
      name: 'the folded toolbar',
      open: openFolded,
      sub: 'Reset the camera',
      between: 'Expand the viewport',
      target: 'Front',
      straight: 'Spin',
    },
    {
      name: 'a context menu',
      open: openContext,
      sub: 'Color',
      between: 'Hide',
      target: 'By Weight',
      straight: 'More',
    },
  ] as const;

  for (const c of cases) {
    it(`${c.name}: a diagonal into the flyout across "${c.between}" keeps it and reaches its row`, async () => {
      const from = await c.open();
      const fly = (await page.evaluate(() => window.menus.flyouts()))[0];
      const target = center(await row(c.target));
      const p = await path(target, 24);
      await wait(AimStopMs * 2);
      const hovered = await page.evaluate(() => window.menus.hovered());
      const lost = p.trace.filter((s) => !s.flyouts.includes(c.sub)).length;
      const dx = Math.round(target.x - center(from).x);
      const dy = Math.round(target.y - center(from).y);
      console.log(
        `${c.name}: flyout on the ${fly.side}, ${Math.round(fly.box.y - from.y)} px from its row's top to its own, ` +
          `${Math.round(fly.box.y + fly.box.height - from.y - from.height)} px past its row's bottom; a diagonal of ` +
          `${dx}, ${dy} px in ${p.trace.length} moves (${p.ms} ms), rows crossed ${p.crossed.join(' → ')}; moves ` +
          `without the flyout ${lost}; ${AimStopMs * 2} ms after: flyouts [${(await flyouts()).join(', ')}], the ` +
          `pointer on "${hovered}"`,
      );
      expect(p.crossed).toContain(c.between);
      expect(lost).toBe(0);
      expect(await flyouts()).toEqual([c.sub]);
      expect(hovered).toBe(c.target);
    });

    it(`${c.name}: a diagonal that stops on "${c.between}" switches after the stop`, async () => {
      const from = await c.open();
      const between = await row(c.between);
      const target = center(await row(c.target));
      // toward the flyout's row, stopping on the row between
      const start = center(from);
      const stopAt = { x: start.x + (target.x - start.x) / 4, y: center(between).y };
      const p = await path(stopAt, 6);
      const kept = p.trace.every((s) => s.flyouts.includes(c.sub));
      const switched = await until(async () => !(await flyouts()).includes(c.sub));
      console.log(
        `${c.name}: stopped on "${c.between}" after ${p.trace.length} moves (${p.ms} ms); kept while moving: ${kept}; ` +
          `switched ${switched} ms after the stop (AimStopMs ${AimStopMs})`,
      );
      expect(kept).toBe(true);
      expect(switched).toBeGreaterThanOrEqual(AimStopMs * 0.5);
      expect(switched).toBeLessThan(AimStopMs * 4);
    });

    it(`${c.name}: a straight move to "${c.straight}" across "${c.between}" switches at once`, async () => {
      const from = await c.open();
      const to = await row(c.straight);
      const p = await path({ x: center(from).x, y: center(to).y }, 12);
      const first = p.trace.findIndex((s) => s.over === c.between);
      const at = p.trace[first];
      console.log(
        `${c.name}: straight across ${p.crossed.join(' → ')} in ${p.trace.length} moves (${p.ms} ms); at the first ` +
          `move over "${c.between}" the flyouts were [${at?.flyouts.join(', ')}]`,
      );
      expect(first).toBeGreaterThanOrEqual(0);
      expect(at.flyouts).not.toContain(c.sub);
    });
  }
});

describe('a menu’s width', () => {
  it('at most 320 px: a long value wraps at its row’s end, the labels whole, a short row as it was', async () => {
    const { menu, rows } = await page.evaluate(() => window.menus.openLong());
    expect(menu.width).toBeLessThanOrEqual(320);
    const [short, long] = rows;
    expect(short.row.height).toBe(24);
    expect(short.label.height).toBe(16);
    expect(long.label.height).toBe(16);
    expect(long.hint.height).toBeGreaterThan(16);
    expect(long.row.height).toBeGreaterThan(24);
    // both end at the same place, inside the menu
    expect(Math.abs(short.hint.right - long.hint.right)).toBeLessThan(1);
    expect(long.hint.right).toBeLessThan(menu.right);
    expect(long.hint.left).toBeGreaterThan(long.label.right);
    await page.evaluate(() => window.menus.closeAll());
  });
});
