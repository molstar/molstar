/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A select's list under its field in Chromium (styles §10, a grouped select), by hand (`pnpm -C packages/ui
// test:browser`): in a window too low for the list, it scrolls in the room on its side and never covers the field, also
// once its groups open in it. The page is `select-below.fixture.tsx` (`openFixture`).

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
