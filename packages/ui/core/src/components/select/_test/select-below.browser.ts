/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A select's list under its field in Chromium (styles §10, a grouped select), by hand (`pnpm -C packages/ui/core
// test:browser`): in a window too low for the list, it scrolls in the room on its side and never covers the field, also
// once its groups open in it; it opens with a late option in sight, and keeps its side while a search narrows it. The
// page is `select-below.fixture.tsx` (`openFixture`).

import { afterAll, beforeAll, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';

let fixture: FixturePage;

beforeAll(async () => {
  const viewport = { width: 800, height: 300 };
  fixture = await openFixture('select-below', 'components/select/_test/select-below.fixture.tsx', viewport);
  expect(fixture.errors).toEqual([]);
});

afterAll(async () => {
  await fixture?.close();
});

for (const [id, side] of [
  ['top', 'below'],
  ['grouped', 'below'],
  ['end', 'above'],
] as const)
  it(`${id}: the list ${side} its field, scrolling in the room there, the field in sight`, async () => {
    const { page } = fixture;
    await page.evaluate((id) => window.selectBelow.open(id), id);
    if (id === 'grouped') await page.evaluate((id) => window.selectBelow.openGroups(id), id);
    const m = await page.evaluate((id) => window.selectBelow.measure(id), id);
    console.log(`${id}: ${JSON.stringify(m)}`);
    if (process.env.MOLSTAR_BROWSER_OUT) await page.screenshot({ path: `${fixture.out}/${id}.png` });
    expect(m).toMatchObject({ side, scrolls: true, onScreen: true });
    expect(m.gap).toBeCloseTo(2, 0);
    expect(m.height).toBeGreaterThan(100);
    await page.keyboard.press('Escape');
  });

it('late: opened with its current option, far down, about its middle and focused', async () => {
  const { page } = fixture;
  await page.evaluate(() => window.selectBelow.open('late'));
  expect(await page.evaluate(() => document.activeElement?.textContent)).toBe('Option 30');
  const off = await page.evaluate(() => window.selectBelow.offMiddle());
  console.log(`late: ${off}`);
  expect(off).toBeLessThan(0.15);
  if (process.env.MOLSTAR_BROWSER_OUT) await page.screenshot({ path: `${fixture.out}/late.png` });
  await page.keyboard.press('Escape');
});

it('typed: above its field, it stays there while the search leaves one option, which would fit below', async () => {
  const { page } = fixture;
  await page.evaluate(() => window.selectBelow.open('typed'));
  expect(await page.evaluate(() => window.selectBelow.measure('typed'))).toMatchObject({ side: 'above' });
  const sides: (string | undefined)[] = [];
  for (const c of '17') {
    await page.keyboard.type(c);
    await page.evaluate(() => window.selectBelow.settle());
    const m = await page.evaluate(() => window.selectBelow.measure('typed'));
    console.log(`typed: ${JSON.stringify(m)}`);
    expect(m.gap).toBeCloseTo(2, 0);
    sides.push(m.side);
  }
  expect(sides).toEqual(['above', 'above']);
  // the window grown: room below for all of it, chosen again
  await page.setViewportSize({ width: 800, height: 700 });
  await page.evaluate(() => window.selectBelow.settle());
  expect(await page.evaluate(() => window.selectBelow.measure('typed'))).toMatchObject({ side: 'below' });
  await page.setViewportSize({ width: 800, height: 300 });
  await page.keyboard.press('Escape');
  await page.keyboard.press('Escape');
});
