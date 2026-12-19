/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A form's generated rows and an app's own `Row`s in one section in Chromium (styles §5, params §2), by hand
// (`pnpm -C packages/ui/core test:browser`): one label column, one value column, label and value on one line, and the
// line under a row (an error, why it is disabled, a note) under its value, also where the value is under its label. The page is
// `row-columns.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';
import type { RowBoxes } from './row-columns.fixture.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('row-columns', 'components/params/_test/row-columns.fixture.tsx');
  page = fixture.page;
  const ready = await page.evaluate(() => window.rowColumns.ready());
  expect(fixture.errors).toEqual([]);
  expect(ready).toBe(true);
});

afterAll(async () => {
  await fixture?.close();
});

const measure = (w: number): Promise<RowBoxes[]> => page.evaluate((w) => window.rowColumns.measure(w), w);
const names = (rows: RowBoxes[], of: (r: RowBoxes) => boolean) => rows.filter(of).map((r) => r.name);

describe('generated rows and own rows in Chromium', () => {
  for (const [w, stacked] of [
    [360, ['Notes']],
    [290, ['Place', 'Notes']],
    [200, ['Unit', 'Style', 'Count', 'Size', 'Title', 'Place', 'Notes', 'Depth', 'Width', 'Read as']],
  ] as const)
    it(`${w} px: one label column, one value column, one line; a note under its value`, async () => {
      const rows = await measure(w);
      expect(names(rows, (r) => r.stacked)).toEqual(stacked);
      const beside = rows.filter((r) => !r.stacked);
      // the values of each way a row is laid out start at one x; a stacked one's where its label does
      expect(new Set(rows.map((r) => Math.round(r.label))).size).toBe(1);
      for (const r of rows) if (r.stacked) expect.soft(r.value, `${r.name}: value`).toBeCloseTo(r.label, 0);
      if (w !== 200) expect(new Set(beside.map((r) => Math.round(r.value))).size).toBe(1);
      for (const r of beside) expect.soft(Math.abs(r.off), `${r.name}: line`).toBeLessThanOrEqual(0.5);
      const noted = rows.filter((r) => r.note);
      expect(noted.map((r) => r.name)).toEqual(['Count', 'Title', 'Shown', 'Place', 'Notes', 'Depth', 'Width']);
      for (const r of noted) {
        // a switch beside its label in the narrow form: its note from the row's start
        const x = w === 200 && r.name === 'Shown' ? r.label - r.value : 0;
        expect.soft(r.note!.x, `${r.name}: note`).toBeCloseTo(x, 0);
        expect.soft(r.note!.y, `${r.name}: note`).toBeGreaterThanOrEqual(-0.5);
      }
    });
});
