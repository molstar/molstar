/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage's bottom row beside a docked column in Chromium (stage §2, Who yields), by hand (`pnpm -C packages/ui
// test:browser`): the chips cut first, then the status, never the corner, and nothing over anything; a cut message is
// whole on hover (status §2). The page is `bottom-row.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';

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

const measure = async (id: string) => {
  const m = await page.evaluate((id) => window.bottomRow.measure(id), id);
  console.log(`${id}: ${JSON.stringify(m)}`);
  // left to right, inside the room, nothing over anything
  const parts = [m.status, ...m.chips.filter((c) => c.right - c.left > 0), m.tools];
  expect(m.status.left).toBeGreaterThanOrEqual(m.docked);
  for (let i = 1; i < parts.length; i++) expect.soft(parts[i].left).toBeGreaterThanOrEqual(parts[i - 1].right - 0.5);
  expect(m.tools.right).toBeLessThanOrEqual(m.width);
  return m;
};

describe('the bottom row beside a docked column in Chromium', () => {
  it('800 px: the chips give way first, then a long message is cut; the corner keeps its width', async () => {
    const long = await measure('long-800');
    const short = await measure('short-800');
    expect(long.status.cut).toBe(true);
    expect(short.status.cut).toBe(false);
    const width = (p: { left: number; right: number }) => p.right - p.left;
    expect(width(long.tools)).toBeCloseTo(width(short.tools), 0);
    expect(width(long.slot)).toBeLessThan(width(short.slot));
    // a short message whole while the chips are cut beside it
    expect(short.chips.some((c) => c.cut)).toBe(true);
  });

  it('1440 px: a long message whole, the chips what it leaves; room for all, the chips whole in the middle', async () => {
    const long = await measure('long-1440');
    expect(long.status.cut).toBe(false);
    const short = await measure('short-1440');
    expect(short.status.cut).toBe(false);
    expect(short.chips.every((c) => !c.cut)).toBe(true);
    const middle = (short.docked + short.width) / 2;
    expect((short.slot.left + short.slot.right) / 2).toBeCloseTo(middle, -0.5);
  });

  it('with `reserve`: a long message stops at its side of the middle, which stays in the middle', async () => {
    const m = await measure('reserve-1440');
    expect(m.status.cut).toBe(true);
    const middle = (m.docked + m.width) / 2;
    expect(m.status.right).toBeLessThanOrEqual(middle - 80);
    expect(m.slot.left).toBeLessThanOrEqual(middle - 80);
    expect(m.slot.right).toBeGreaterThanOrEqual(middle + 80);
  });

  it('a cut message is whole on hover, then what a press does', async () => {
    await page.hover('#long-800 [data-kind="error"] [data-tip-part]');
    await page.waitForTimeout(700);
    const tip = await page.evaluate(
      () => document.querySelector('#long-800 [role="tooltip"]:popover-open')?.textContent,
    );
    expect(tip).toMatch(/^The archive has no entry .* given there · Show the problems in the log$/);
  });
});
