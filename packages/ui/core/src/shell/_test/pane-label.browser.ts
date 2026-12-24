/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A pane's label in Chromium (shell §2.1, The pane's label), by hand (`pnpm -C packages/ui/core test:browser`): a block as
// the toolbar line's at each pane's top left; one toolbar, the active pane's; a double click beside its button fills the
// area and back; its menu from the keyboard. The page is `pane-label.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';
import type { PaneLabelsPage } from './pane-label.fixture.js';

declare const window: { paneLabels: PaneLabelsPage };

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('pane-label', 'shell/_test/pane-label.fixture.tsx', { width: 1100, height: 760 });
  page = fixture.page;
});
beforeEach(async () => {
  await page.reload();
  await page.evaluate(() => window.paneLabels.ready());
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const panes = async () => {
  const all = await page.evaluate(() => window.paneLabels.panes());
  for (const p of all)
    console.log(
      `${p.box.left},${p.box.top} ${p.box.width}x${p.box.height}: ${p.blocks
        .map((b) => `${b.name} ${b.left},${b.top} h${b.height} room ${b.room}`)
        .join(' | ')}`,
    );
  return all;
};
/** The labels shown, in the panes' order. */
const label = async (i: number) => {
  const shown = [];
  for (const l of await page.$$('[data-msui-stage] [data-stage-block]')) if (await l.boundingBox()) shown.push(l);
  return shown[i];
};
/** A double click on a label's block beside its button: on its words' end. */
const besideButton = async (i: number) => {
  const r = (await (await label(i)).boundingBox())!;
  await page.mouse.dblclick(r.x + r.width - 10, r.y + r.height / 2);
  await page.waitForTimeout(300);
};
const button = async (i: number) => (await (await label(i)).$('button'))!;

describe('a pane’s label in Chromium', () => {
  it('four panes: a label each at the top left, the line’s block; one toolbar, the active pane’s', async () => {
    const all = await panes();
    expect(all).toHaveLength(4);
    for (const p of all) {
      const [l] = p.blocks.filter((b) => b.name === 'label');
      expect.soft([l.left, l.top, l.height, l.nested]).toEqual([8, 8, 36, false]);
      expect.soft(l.room).toBeGreaterThanOrEqual(8);
    }
    expect(all.filter((p) => p.blocks.some((b) => b.name === 'toolbar'))).toHaveLength(1);
    // another pane pressed: the toolbar is its
    const second = all[1].box;
    await page.mouse.click(second.left + second.width / 2, second.top + second.height / 2);
    await page.waitForTimeout(300);
    expect((await panes()).map((p) => p.blocks.some((b) => b.name === 'toolbar'))).toEqual([false, true, false, false]);
  });

  it('a double click beside its button fills the area with its pane, and a second brings every pane back', async () => {
    await besideButton(1);
    const one = await panes();
    expect(one).toHaveLength(1);
    expect(one[0].box.width).toBeGreaterThan(900);
    await besideButton(0);
    expect(await panes()).toHaveLength(4);
    // on its button, the two clicks open and close the menu: nothing fills
    await (await button(2)).dblclick();
    await page.waitForTimeout(300);
    expect(await panes()).toHaveLength(4);
  });

  it('its menu from the keyboard: the app’s choices first, then the pane’s rows; Maximize fills', async () => {
    await (await button(1)).focus();
    await page.keyboard.press('Enter');
    await page.waitForSelector('[role="menu"]');
    const rows = await page.$$eval('[role="menu"] [role^="menuitem"]', (els) => els.map((e) => e.textContent?.trim()));
    expect(rows.slice(0, 4)).toEqual(['Front', 'Side', 'Top', 'Maximize']);
    await page.keyboard.press('ArrowDown');
    await page.keyboard.press('Enter');
    await page.waitForTimeout(200);
    expect(await (await label(1)).evaluate((el) => el.textContent)).toMatch(/, Side$/);
    await (await button(1)).focus();
    await page.keyboard.press('Enter');
    await page.waitForSelector('[role="menu"]');
    for (let i = 0; i < 8; i++) {
      if ((await page.evaluate(() => document.activeElement?.textContent?.trim())) === 'Maximize') break;
      await page.keyboard.press('ArrowDown');
    }
    await page.keyboard.press('Enter');
    await page.waitForTimeout(300);
    expect(await panes()).toHaveLength(1);
  });
});
