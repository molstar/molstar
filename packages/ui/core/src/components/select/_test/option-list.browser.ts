/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A list of many options in Chromium (`OptionList` with its search; styles §8.5, selection §1), by hand (`pnpm -C
// packages/ui/core test:browser`): an option focused by the keyboard draws its ring whole; a Shift press leaves the
// focus on the option pressed, so Shift+↓ grows the range. The page is `option-list.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';
import { expectWholeRing } from '../../../_test/expect-ring.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('option-list', 'components/select/_test/option-list.fixture.tsx');
  page = fixture.page;
  await page.evaluate(() => window.optionList.frame());
  expect(fixture.errors).toEqual([]);
});

afterAll(async () => {
  await fixture?.close();
});

describe('an option list in Chromium', () => {
  it('an option focused by the keyboard draws its ring whole, inset in the row', async () => {
    await page.focus('input');
    await page.keyboard.press('ArrowDown');
    await page.keyboard.press('ArrowDown');
    await page.evaluate(() => window.optionList.frame());
    const r = await page.evaluate(() => window.optionList.ring());
    expect(r.on).toMatch(/^Option \d/);
    expectWholeRing('an option list', r);
  });

  it('a Shift press leaves the focus on the row pressed; Shift+↓ then grows the range', async () => {
    const row = (i: number) => `[role="option"]:nth-of-type(${i + 1})`;
    const focused = () => page.evaluate(() => document.activeElement?.textContent);
    await page.click(row(2));
    await page.click(row(5), { modifiers: ['Shift'] });
    expect(await focused()).toMatch(/5$/);
    await page.keyboard.press('Shift+ArrowDown');
    expect(await focused()).toMatch(/6$/);
    expect(await page.locator('[aria-selected="true"]').count()).toBe(5);
  });
});
