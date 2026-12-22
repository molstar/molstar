/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Colors for a drawing in Chromium (styles §1.1), by hand (`pnpm -C packages/ui/core test:browser`): what only a CSS
// engine shows, forced colors and a computed color scheme. The page is `theme-colors.fixture.tsx`.

import type { Page } from 'playwright';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';
import type { ThemeColorsPage } from './theme-colors.fixture.js';

declare const window: { themeColors: ThemeColorsPage };

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('theme-colors', 'styles/_test/theme-colors.fixture.tsx');
  page = fixture.page;
});
beforeEach(async () => {
  await page.emulateMedia({ forcedColors: 'none' });
  await page.reload();
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

describe('colors for a drawing in Chromium', () => {
  it('under forced colors each is itself: the system’s apart from each other, a theme’s its own', async () => {
    await page.emulateMedia({ forcedColors: 'active' });
    const values = ['Canvas', 'CanvasText', 'Highlight', 'GrayText', 'color-mix(in srgb, red 50%, blue)'];
    const read = await page.evaluate((v) => window.themeColors.resolve(v), values);
    expect(read).not.toContain(undefined);
    expect(new Set(read).size).toBe(values.length);
    expect(read[4]).toBe(0x800080);
  });

  it('a host’s own color scheme is followed: in a style, and by an attribute of its own', async () => {
    await page.addStyleTag({ content: ':root[data-mode="day"] { color-scheme: light }' });
    await page.evaluate(() => window.themeColors.host('style', 'color-scheme: light'));
    expect(await page.evaluate(() => window.themeColors.told())).toEqual({ told: 1, mark: 0x010203 });
    await page.evaluate(() => window.themeColors.host('style', ''));
    expect(await page.evaluate(() => window.themeColors.told())).toEqual({ told: 2, mark: 0x040506 });
    // an attribute that changes no scheme tells nothing
    await page.evaluate(() => window.themeColors.host('data-other', '1'));
    expect(await page.evaluate(() => window.themeColors.told())).toMatchObject({ told: 2 });
    await page.evaluate(() => window.themeColors.host('data-mode', 'day'));
    expect(await page.evaluate(() => window.themeColors.told())).toEqual({ told: 3, mark: 0x010203 });
  });
});
