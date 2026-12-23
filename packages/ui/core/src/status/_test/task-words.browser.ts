/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A task's words in a narrow line in Chromium (status §2), by hand (`pnpm -C packages/ui/core test:browser`): roomy, the
// label and its words whole; narrow, the label cut first, to its first word, then the words cut;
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
    it(`narrow (${w} px): the label keeps its first word, the words are cut inside the line`, async () => {
      const m = await measure(w);
      console.log(`${w}: ${JSON.stringify(m)}`);
      expect(m.labelWidth).toBeGreaterThanOrEqual(m.firstWord - 0.5);
      expect(m.wordsCut).toBe(true);
      expect(m.wordsDrawnCut).toBe(true);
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

describe('a message past its three lines', () => {
  const Text =
    'The structure could not be read: the assembly names chains that the file does not hold, so nothing was drawn and the previous scene was left as it was.';
  const words = Text.split(' ');

  it.each([170, 214, 260])('%i px: it ends after a whole word, then "…"', async (width) => {
    const picture = async (text: string, lines: number) => {
      await page.evaluate(([t, w, l]) => window.taskWords.message(t, w, l), [text, width, lines] as const);
      return (await page.screenshot({ clip: { x: 0, y: 0, width: 300, height: 120 }, animations: 'allow' })).toString(
        'base64',
      );
    };
    // the picture of a shorter text that ends so and fits: the space before the "…" is there or not
    const cut = await picture(Text, 3);
    const same: number[] = [];
    for (let n = 1; n < words.length; n++) {
      const start = words.slice(0, n).join(' ');
      if ((await picture(`${start}…`, 99)) === cut || (await picture(`${start} …`, 99)) === cut) same.push(n);
    }
    expect(same).toHaveLength(1);
  });
});
