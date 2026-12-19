/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A task's words in a narrow line in Chromium (status §2), by hand (`pnpm -C packages/ui/core test:browser`): roomy, the
// label and its words whole; narrow, the label cut first, to its first word, then the words shrinking to an ellipsis;
// nothing runs past the line (its clip never cuts a glyph); a task's parts shrink with its label. The page is
// `task-words.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('task-words', 'status/_test/task-words.fixture.tsx');
  page = fixture.page;
  const ready = await page.evaluate(() => window.taskWords.ready());
  expect(fixture.errors).toEqual([]);
  expect(ready).toBe(true);
});

afterAll(async () => {
  await fixture?.close();
});

const measure = (w: number) => page.evaluate((w) => window.taskWords.measure(w), w);

describe('a task’s words in a line in Chromium', () => {
  it('roomy (480 px): the words whole, nothing past the line', async () => {
    const m = await measure(480);
    console.log(`480: ${JSON.stringify(m)}`);
    expect(m.wordsCut).toBe(false);
    expect(m.wordsWidth).toBeGreaterThanOrEqual(m.wordsWhole - 1);
    expect(m.past).toBeLessThanOrEqual(0.5);
  });

  for (const w of [200, 180])
    it(`narrow (${w} px): the label keeps its first word, the words end in an ellipsis inside the line`, async () => {
      const m = await measure(w);
      console.log(`${w}: ${JSON.stringify(m)}`);
      expect(m.labelWidth).toBeGreaterThanOrEqual(m.firstWord - 0.5);
      expect(m.wordsCut).toBe(true);
      expect(m.wordsEllipsis).toBe('ellipsis');
      expect(m.wordsWidth).toBeGreaterThan(0);
      expect(m.past).toBeLessThanOrEqual(0.5);
    });

  it('narrow, a task with parts: its label and its parts shrink together, the label not cut to its minimum first', async () => {
    const m = await page.evaluate(() => window.taskWords.measureParts());
    console.log(`parts: ${JSON.stringify(m)}`);
    expect(m.partsWidth).toBeLessThan(m.partsWhole - 1);
    expect(m.labelWidth).toBeGreaterThan(m.labelMin + 1);
  });
});
