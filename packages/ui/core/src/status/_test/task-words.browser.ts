/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A task's two lines in Chromium (status §2), by hand (`pnpm -C packages/ui/core test:browser`): its label over what it
// does now, both whole in a wide line; in a narrow one the words are cut and nothing runs past the line (its clip never
// cuts a glyph); its parts are on the second line, whole. The page is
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
    // its name is on a line of its own
    expect(m.wordsTop).toBeGreaterThanOrEqual(m.labelBottom - 0.5);
    expect(m.labelText).toBe('Loading the archive of notes');
  });

  for (const w of [200, 180])
    it(`narrow (${w} px): the label keeps its first word, the words stay inside the line`, async () => {
      const m = await measure(w);
      console.log(`${w}: ${JSON.stringify(m)}`);
      expect(m.labelWidth).toBeGreaterThanOrEqual(m.firstWord - 0.5);
      expect(m.wordsDrawnCut).toBe(m.wordsCut);
      expect(m.wordsWidth).toBeGreaterThan(0);
      expect(m.past).toBeLessThanOrEqual(0.5);
    });

  it('narrow, a task with parts: its parts have a line of their own, whole, and so has its label', async () => {
    const m = await page.evaluate(() => window.taskWords.measureParts());
    console.log(`parts: ${JSON.stringify(m)}`);
    expect(m.partsWidth).toBeGreaterThanOrEqual(m.partsWhole - 0.5);
    expect(m.labelWidth).toBeGreaterThan(m.labelMin + 1);
  });
});

describe('a message past its one line', () => {
  const Text =
    'The structure could not be read: the assembly names chains that the file does not hold, so nothing was drawn and the previous scene was left as it was.';
  const words = Text.split(' ');

  it.each([170, 214, 260])('%i px: it ends after a whole word, then "…"', async (width) => {
    const picture = async (text: string) => {
      const isCut = await page.evaluate(([t, w]) => window.taskWords.message(t, w), [text, width] as const);
      const shot = (
        await page.screenshot({ clip: { x: 0, y: 0, width: 300, height: 120 }, animations: 'allow' })
      ).toString('base64');
      return { shot, isCut };
    };
    // the picture of a shorter text that ends so and fits: the space before the "…" is there or not
    const cut = await picture(Text);
    expect(cut.isCut).toBe(true);
    const same: number[] = [];
    for (let n = 1; n < words.length; n++) {
      const start = words.slice(0, n).join(' ');
      for (const end of ['…', ' …']) {
        const whole = await picture(`${start}${end}`);
        if (!whole.isCut && whole.shot === cut.shot) same.push(n);
      }
    }
    expect(same).toHaveLength(1);
  });

  it('with nothing to press, the keyboard and a held finger read the whole of it; one that fits is no stop', async () => {
    expect(await page.evaluate((t) => window.taskWords.plain(t, 200), Text)).toBe(true);
    // (past the page's other tasks, whose Cancels are stops too)
    for (let i = 0; i < 20 && !(await page.evaluate(() => window.taskWords.isAt())); i++)
      await page.keyboard.press('Tab');
    await expect.poll(() => page.evaluate(() => window.taskWords.tip())).toBe(Text);
    expect(await page.evaluate((t) => window.taskWords.plain(t, 200), Text)).toBe(true);
    await page.evaluate(() => window.taskWords.holdFinger());
    expect(await page.evaluate(() => window.taskWords.tip())).toBe(Text);
    expect(await page.evaluate(() => window.taskWords.plain('Saved', 200))).toBe(false);
  });
});
