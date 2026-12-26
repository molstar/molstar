/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The answer to a press in Chromium (commands §4.7), by hand (`pnpm -C packages/ui/core test:browser`): painted within
// 50 ms though the run then holds the thread for a second; without the page's paint, only after it. The page is
// `painted.fixture.tsx`.

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';

let fixture: FixturePage;
beforeAll(async () => {
  fixture = await openFixture('painted', 'commands/_test/painted.fixture.tsx');
  expect(fixture.errors).toEqual([]);
  expect(await fixture.page.evaluate(() => window.painted.ready())).toBe(true);
});
afterAll(async () => {
  await fixture?.close();
});

describe('a press whose run holds the thread', () => {
  const answered = async (id: string) => {
    const { page } = fixture;
    await page.evaluate(() => window.painted.reset());
    await page.click(`#${id}`);
    await page.waitForFunction(() => window.painted.ran() === 1);
    await page.waitForTimeout(200);
    return page.evaluate(() => window.painted.longest());
  };

  it('is answered on the screen first', async () => {
    // the best of three: about the run's own time, not what else the machine does
    const waits = Math.min(await answered('waits'), await answered('waits'), await answered('waits'));
    const holds = await answered('holds');
    console.log(`press to paint: ${waits} ms, without the page's paint ${holds} ms`);
    expect(waits).toBeLessThanOrEqual(50);
    expect(holds).toBeGreaterThan(900);
  });
});
