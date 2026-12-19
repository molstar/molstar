/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every list in Chromium (styles §8.5, selection §1, playback §3), by hand (`pnpm -C packages/ui/core test:browser`): a row
// focused by the keyboard draws its ring whole, inset in the row, in the tree, the grouped list, the virtual list, a
// listbox of many and the steps' list; a Shift press in a listbox and a virtual list leaves the focus on the row
// pressed, so Shift+↓ grows the range; the steps' list opens with its current step in view; the stepper's leading icon
// is decoration (no role, no pointer, no hover fill; a press opens nothing). The page is `list-rings.fixture.tsx`
// (`openFixture`); `MOLSTAR_BROWSER_SHOTS` names a folder for a screenshot of each focused row.

import { join } from 'node:path';
import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('list-rings', 'components/list/_test/list-rings.fixture.tsx');
  page = fixture.page;
  const ready = await page.evaluate(() => window.lists.ready());
  expect(fixture.errors).toEqual([]);
  expect(ready).toBe(true);
});

afterAll(async () => {
  await fixture?.close();
});

/** A screenshot of a list's box with its focused row, into `MOLSTAR_BROWSER_SHOTS` when set. */
async function shot(id: string) {
  const dir = process.env.MOLSTAR_BROWSER_SHOTS;
  if (dir) await page.locator(`#${id}`).screenshot({ path: join(dir, `ring-${id}.png`) });
}

describe('a focused row’s ring in Chromium', () => {
  const cases: [string, () => Promise<void>][] = [
    [
      'tree',
      async () => {
        await page.focus('#tree [role="treeitem"]');
        await page.keyboard.press('ArrowDown');
      },
    ],
    [
      'grouped',
      async () => {
        await page.focus('#grouped [data-entry^="r:"] [role="treeitem"]');
        await page.keyboard.press('ArrowDown');
      },
    ],
    [
      'vlist',
      async () => {
        await page.focus('#vlist [data-line="v0"]');
        await page.keyboard.press('ArrowDown');
      },
    ],
    [
      'options',
      async () => {
        await page.focus('#options input');
        await page.keyboard.press('ArrowDown');
        await page.keyboard.press('ArrowDown');
      },
    ],
    [
      'steps',
      async () => {
        await page.click('#steps button[aria-expanded]');
        await page.evaluate(() => window.lists.frame());
        await page.keyboard.press('ArrowDown');
      },
    ],
  ];
  for (const [id, focus] of cases)
    it(`${id}: drawn whole, inset in the row`, async () => {
      await focus();
      await page.evaluate(() => window.lists.frame());
      const r = await page.evaluate(() => window.lists.ring());
      await shot(id);
      console.log(
        `ring in ${id}: ${r.style} ${r.width}px, offset ${r.offset}px, room to the clip ${r.room.toFixed(1)}px, ` +
          `row ${r.height}px (on "${await page.evaluate(() => window.lists.focused())}")`,
      );
      expect(r.where).toBe(id);
      expect(r.style).not.toBe('none');
      expect(r.offset).toBeLessThanOrEqual(-r.width);
      expect(r.room).toBeGreaterThanOrEqual(0);
    });
});

describe('a Shift press in Chromium', () => {
  for (const [id, row] of [
    ['options', (i: number) => `#options [role="option"]:nth-of-type(${i + 1})`],
    ['vlist', (i: number) => `#vlist [data-line="v${i}"]`],
  ] as const)
    it(`${id}: the focus on the row pressed; Shift+↓ then grows the range`, async () => {
      await page.click(row(2));
      await page.click(row(5), { modifiers: ['Shift'] });
      const after = await page.evaluate(() => window.lists.focused());
      await page.keyboard.press('Shift+ArrowDown');
      const moved = await page.evaluate(() => window.lists.focused());
      const members = await page.evaluate(
        (id) => [...document.querySelectorAll(`#${id} [aria-selected="true"]`)].map((e) => e.textContent),
        id,
      );
      console.log(`${id}: after Shift+click "${after}", after Shift+↓ "${moved}", members ${members.join(', ')}`);
      expect(after).toMatch(/5$/);
      expect(moved).toMatch(/6$/);
      expect(members).toHaveLength(5);
    });
});

describe('the steps’ list in Chromium', () => {
  /** The list closed (a press on its position, the list open from a case before). */
  const closed = async () => {
    if (await page.evaluate(() => window.lists.stepsOpen())) await page.click('#steps button[aria-expanded]');
    expect(await page.evaluate(() => window.lists.stepsOpen())).toBe(false);
  };

  it('opens with the current step (the 20th of 32) in view', async () => {
    await closed();
    await page.click('#steps button[aria-expanded]');
    await page.evaluate(() => window.lists.frame());
    await page.evaluate(() => window.lists.frame());
    const v = await page.evaluate(() => window.lists.currentInView());
    console.log(`current step out of view ${v.outOfView}px, rows scrolled ${v.scrollTop}px`);
    expect(v.outOfView).toBe(0);
    expect(v.scrollTop).toBeGreaterThan(0);
  });

  it('the stepper’s leading icon is decoration: no role, no pointer, no hover fill; a press opens nothing', async () => {
    await closed();
    const before = await page.evaluate(() => window.lists.lead());
    const at = await page.evaluate(() => window.lists.leadBox());
    await page.mouse.move(at.x, at.y);
    const hovered = await page.evaluate(() => window.lists.lead());
    await page.mouse.click(at.x, at.y);
    const opened = await page.evaluate(() => window.lists.stepsOpen());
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
