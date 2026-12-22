/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stepper's list of steps in Chromium (styles §8.5, playback §3), by hand (`pnpm -C packages/ui/core test:browser`): a
// step focused by the keyboard draws its ring whole; the list opens with its current step in view; the stepper's leading
// icon is decoration (no role, no pointer, no hover fill; a press opens nothing). The page is `step-list.fixture.tsx`
// (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';
import { expectWholeRing } from '../../../_test/expect-ring.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('step-list', 'components/playback/_test/step-list.fixture.tsx');
  page = fixture.page;
  await page.evaluate(() => window.stepList.frame());
  expect(fixture.errors).toEqual([]);
});

afterAll(async () => {
  await fixture?.close();
});

describe('the steps’ list in Chromium', () => {
  /** The list closed (a press on its position, the list open from a case before). */
  const closed = async () => {
    if (await page.evaluate(() => window.stepList.stepsOpen())) await page.click('button[aria-expanded]');
    expect(await page.evaluate(() => window.stepList.stepsOpen())).toBe(false);
  };

  it('a step focused by the keyboard draws its ring whole, inset in the row', async () => {
    await closed();
    await page.click('button[aria-expanded]');
    await page.evaluate(() => window.stepList.frame());
    await page.keyboard.press('ArrowDown');
    await page.evaluate(() => window.stepList.frame());
    const r = await page.evaluate(() => window.stepList.ring());
    expect(r.on).toMatch(/Scene \d/);
    expectWholeRing('the steps’ list', r);
  });

  it('opens with the current step (the 20th of 32) in view', async () => {
    await closed();
    await page.click('button[aria-expanded]');
    await page.evaluate(() => window.stepList.frame());
    await page.evaluate(() => window.stepList.frame());
    const v = await page.evaluate(() => window.stepList.currentInView());
    console.log(`current step out of view ${v.outOfView}px, rows scrolled ${v.scrollTop}px`);
    expect(v.outOfView).toBe(0);
    expect(v.scrollTop).toBeGreaterThan(0);
  });

  it('the stepper’s leading icon is decoration: no role, no pointer, no hover fill; a press opens nothing', async () => {
    await closed();
    const before = await page.evaluate(() => window.stepList.lead());
    const at = await page.evaluate(() => window.stepList.leadBox());
    await page.mouse.move(at.x, at.y);
    const hovered = await page.evaluate(() => window.stepList.lead());
    await page.mouse.click(at.x, at.y);
    const opened = await page.evaluate(() => window.stepList.stepsOpen());
    console.log(
      `lead: <${before.tag.toLowerCase()}> role ${before.role}, aria-hidden ${before.hidden}, cursor ${hovered.cursor}, ` +
        `fill ${before.background} → hovered ${hovered.background}, a press opens the list: ${opened}`,
    );
    expect(before.tag).toBe('SPAN');
    expect(before.role).toBeNull();
    expect(before.hidden).toBe('true');
    expect(hovered.cursor).not.toBe('pointer');
    expect(hovered.background).toBe(before.background);
    expect(opened).toBe(false);
  });
});
