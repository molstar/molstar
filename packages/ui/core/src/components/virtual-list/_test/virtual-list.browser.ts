/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A virtual list in Chromium (styles §8.5, selection §1), by hand (`pnpm -C packages/ui/core test:browser`): a row
// focused by the keyboard draws its ring whole; a Shift press leaves the focus on the row pressed, so Shift+↓ grows the
// range. The page is `virtual-list.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';
import { expectWholeRing } from '../../../_test/expect-ring.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('virtual-list', 'components/virtual-list/_test/virtual-list.fixture.tsx');
  page = fixture.page;
  await page.evaluate(() => window.virtualList.frame());
  expect(fixture.errors).toEqual([]);
});

afterAll(async () => {
  await fixture?.close();
});

describe('a virtual list in Chromium', () => {
  it('a row focused by the keyboard draws its ring whole, inset in the row', async () => {
    await page.focus('[data-line="v0"]');
    await page.keyboard.press('ArrowDown');
    await page.evaluate(() => window.virtualList.frame());
    const r = await page.evaluate(() => window.virtualList.ring());
    expect(r.on).toBe('Line 1');
    expectWholeRing('a virtual list', r);
  });

  it('a Shift press leaves the focus on the row pressed; Shift+↓ then grows the range', async () => {
    const row = (i: number) => `[data-line="v${i}"]`;
    const focused = () => page.evaluate(() => document.activeElement?.textContent);
    await page.click(row(2));
    await page.click(row(5), { modifiers: ['Shift'] });
    expect(await focused()).toMatch(/5$/);
    await page.keyboard.press('Shift+ArrowDown');
    expect(await focused()).toMatch(/6$/);
    expect(await page.locator('[aria-selected="true"]').count()).toBe(5);
  });
});
