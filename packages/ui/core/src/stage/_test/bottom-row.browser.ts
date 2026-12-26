/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage's bottom row beside a docked column in Chromium (stage §2, Who yields), by hand (`pnpm -C packages/ui/core
// test:browser`): at every width, with a short and a long message, with and without the middle kept clear, nothing lies
// over anything and a chip is whole, or cut to words that still read with its ✕ under the pointer, or not there at all;
// a cut message is whole on hover (status §2). The page is `bottom-row.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';
import type { Box, RowMeasure } from './bottom-row.fixture.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('bottom-row', 'stage/_test/bottom-row.fixture.tsx', { width: 1480, height: 900 });
  page = fixture.page;
  const ready = await page.evaluate(() => window.bottomRow.ready());
  expect(fixture.errors).toEqual([]);
  expect(ready).toBe(true);
});

afterAll(async () => {
  await fixture?.close();
});

const all = new Map<string, RowMeasure>();
const px = (b: Box | undefined) => (b ? Math.round(b.right - b.left) : 0);
const ids = [560, 620, 790, 800, 900, 1000, 1440].flatMap((w) =>
  ['short', 'long'].flatMap((m) => [`${m}-${w}`, `${m}-${w}-reserve`]),
);

beforeAll(async () => {
  expect(await page.evaluate(() => window.bottomRow.cases)).toEqual(ids);
  for (const id of ids) {
    const m = await page.evaluate((id) => window.bottomRow.measure(id), id);
    all.set(id, m);
    const row = m.status.bottom <= m.tools.top ? 'own row' : 'one row';
    console.log(
      `${id}: ${row}, status ${px(m.status)}${m.status.cut ? ' cut' : ''}, chips ${m.chips.map((c) => `${px(c.box)} (words ${c.words})`).join(', ')}, corner ${px(m.tools)}`,
    );
  }
});

const over = (a: Box, b: Box) =>
  Math.min(a.right, b.right) - Math.max(a.left, b.left) > 0.5 &&
  Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top) > 0.5;

describe('the bottom row beside a docked column in Chromium', () => {
  it.each(ids)('%s: nothing over anything; a chip reads, its ✕ under the pointer, or is not there', (id) => {
    const m = all.get(id)!;
    const parts: [string, Box][] = [['status', m.status]];
    m.chips.forEach((c, i) => c.box && parts.push([`chip ${i}`, c.box]));
    parts.push(['corner', m.tools]);
    // over the whole row: its lines come and go, and grow, without covering a message's buttons
    if (m.label) expect.soft(m.label.bottom).toBeLessThanOrEqual(Math.min(m.status.top, m.tools.top));
    for (let i = 0; i < parts.length; i++) {
      const [name, box] = parts[i];
      expect.soft(box.left, `${name} in the free room`).toBeGreaterThanOrEqual(m.docked);
      expect.soft(box.right, `${name} in the free room`).toBeLessThanOrEqual(m.width);
      for (const [other, b] of parts.slice(i + 1)) expect.soft(over(box, b), `${name} over ${other}`).toBe(false);
    }
    // four characters of the chip's 13px text, and the ✕
    for (const c of m.chips) {
      if (!c.box) expect.soft(c.focusable).toBe(0);
      else expect.soft([c.words >= 26, px(c.box) >= 26 + 24, c.pressed]).toEqual([true, true, true]);
    }
    // compact folds the toolbar; else it keeps its width
    if (m.width - m.docked >= 480) expect.soft(px(m.tools)).toBe(px(all.get('short-1440')!.tools));
    // a message keeps room for words
    expect.soft(px(m.status)).toBeGreaterThanOrEqual(Math.min(192, px(all.get('short-1440')!.status)) - 1);
  });

  it('with room for all, every word and the chips in the middle; short of it, the chips are cut, then the message', () => {
    const short = all.get('short-1440')!;
    expect([short.status.cut, ...short.chips.map((c) => c.cut)]).toEqual([false, false, false]);
    const [a, b] = short.chips.map((c) => c.box!);
    expect((a.left + b.right) / 2).toBeCloseTo((short.docked + short.width) / 2, -0.5);
    const long = all.get('long-1440')!;
    // longer than the row: the chips are at their least before its one line is cut
    expect(long.status.cut).toBe(true);
    expect(long.chips.some((c) => c.cut)).toBe(true);
  });

  it('too narrow for its chips cut so far, the last whole ones stay', () => {
    const narrow = all.get('short-560')!.chips.map((c) => !!c.box);
    expect(narrow.filter((b) => b).length).toBeLessThan(2);
    expect(narrow).toEqual([...narrow].sort((a, b) => Number(a) - Number(b)));
  });

  it('with `reserve`, on one row, the middle stays clear of the status and the corner', () => {
    const m = all.get('long-1440-reserve')!;
    const middle = (m.docked + m.width) / 2;
    expect(m.status.bottom).toBeGreaterThan(m.tools.top);
    // it yields the room: its words cut, on its one line (status §2, One line)
    expect(m.status.cut).toBe(true);
    expect(m.status.right).toBeLessThanOrEqual(middle - 80);
    expect(m.tools.left).toBeGreaterThanOrEqual(middle + 80);
  });

  it('a cut message is whole on hover, then what a press does', async () => {
    await page.evaluate(() => window.bottomRow.measure('long-560'));
    await page.hover('#long-560 [data-kind="error"] [data-tip-part]');
    await page.waitForTimeout(700);
    const tip = await page.evaluate(
      () => document.querySelector('#long-560 [role="tooltip"]:popover-open')?.textContent,
    );
    expect(tip).toMatch(/^The archive has no entry .* given there · Show the problems in the log$/);
  });
});
