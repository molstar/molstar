/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The playback bar in a narrow row in Chromium (playback §4, Layouts), by hand (`pnpm -C packages/ui/core
// test:browser`): nothing of it past its end at a phone's width, with a finger's buttons too; and the announcer it
// speaks through makes no page scroll (dom §7). The page is `bar-width.fixture.tsx`.

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('bar-width', 'components/playback/_test/bar-width.fixture.tsx');
  page = fixture.page;
  await page.evaluate(() => window.barWidth.frame());
  expect(fixture.errors).toEqual([]);
});

afterAll(async () => {
  await fixture?.close();
});

const at = (width: number, size: 'sm' | 'lg') =>
  page.evaluate(([w, s]) => window.barWidth.at(w, s), [width, size] as const);

describe('the playback bar in a narrow row', () => {
  it('holds its parts at every width, with a row’s buttons and with a finger’s', async () => {
    const over: string[] = [];
    for (const size of ['sm', 'lg'] as const)
      for (let w = size === 'sm' ? 240 : 320; w <= 640; w += 2) {
        const r = await at(w, size);
        if (r.over > 0.5) over.push(`${size} ${w}: ${r.over.toFixed(0)} px`);
      }
    expect(over).toEqual([]);
  });

  it('a finger’s buttons are 44 px; on a phone the time goes and the position stays', async () => {
    expect(await at(374, 'lg')).toMatchObject({ button: 44, hasTime: false, hasPosition: true });
    expect(await at(600, 'lg')).toMatchObject({ button: 44, hasTime: true, hasPosition: true });
    expect(await at(374, 'sm')).toMatchObject({ button: 24, hasTime: true });
  });

  it('a page one screen high does not scroll for what is announced', async () => {
    expect(await page.evaluate(() => window.barWidth.scrolls())).toBe(0);
  });
});
