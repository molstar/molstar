/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The toolbar line's blocks in Chromium (stage §3.2), by hand (`pnpm -C packages/ui/core test:browser`): one height, one
// edge, none in another, no shadow cut; a tool with a menu square with its badge inside; a tool picked moves no tool.
// The page is `toolbar-line.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';
import type { ToolbarLinePage } from './toolbar-line.fixture.js';

declare const window: { toolbarLine: ToolbarLinePage };

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('toolbar-line', 'stage/_test/toolbar-line.fixture.tsx', { width: 1300, height: 1000 });
  page = fixture.page;
  await page.evaluate(() => window.toolbarLine.ready());
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const blocks = (id: string) => page.evaluate((id) => window.toolbarLine.blocks(id), id);
const buttons = (id: string) => page.evaluate((id) => window.toolbarLine.buttons(id), id);
const cases = ['path', 'chip', 'words', 'selected', 'narrow', 'icon', 'compact'];

describe('the toolbar line in Chromium', () => {
  it.each(cases)('%s: every block 36 high with one edge, none in another, its shadow whole, 8 apart', async (id) => {
    const all = await blocks(id);
    console.log(
      `${id}: ${all.map((b) => `${b.name} ${b.left.toFixed(0)}-${b.right.toFixed(0)} top ${b.top} h ${b.height}`).join(' | ')}`,
    );
    expect(all.length).toBeGreaterThan(0);
    for (const b of all) {
      expect.soft([b.name, b.top, b.height, b.nested], b.name).toEqual([b.name, 8, 36, false]);
      expect
        .soft([b.radius, b.shadow, b.background], b.name)
        .toEqual([all[0].radius, all[0].shadow, all[0].background]);
      expect.soft(b.room, `${b.name}'s shadow`).toBeGreaterThanOrEqual(8);
    }
    for (let i = 1; i < all.length; i++)
      expect.soft(all[i].left - all[i - 1].right, `${all[i].name} after`).toBeGreaterThanOrEqual(7.5);
  });

  it.each(cases)('%s: every button of it 28 high, an icon alone square, a badge inside it', async (id) => {
    for (const b of await buttons(id)) {
      expect.soft([b.name, b.height]).toEqual([b.name, 28]);
      if (b.badge !== undefined) expect.soft([b.width, b.badge >= 1], b.name).toEqual([28, true]);
    }
  });

  it.each(cases)('%s: a menu’s button is bare in its block, no surface around it', async (id) => {
    const around = await page.evaluate(
      (id) =>
        [
          ...document.querySelectorAll(
            `#${id} [data-msui-item-line] [data-line-block] [role="toolbar"], #${id} [data-msui-item-line] [data-line-block] [role="toolbar"] > [role="group"]`,
          ),
        ].map((e) => {
          const s = getComputedStyle(e);
          return `${s.paddingLeft} ${s.boxShadow} ${s.backgroundColor}`;
        }),
      id,
    );
    expect(new Set(around)).toEqual(new Set(['0px none rgba(0, 0, 0, 0)']));
  });

  it('content has all the width it told, a separator before each group, the block as wide as the fit counts', async () => {
    const at = await page.evaluate(() => {
      const root = document.querySelector('#grouped')!;
      const width = (el: Element) => el.getBoundingClientRect().width;
      return {
        boxes: [...root.querySelectorAll('[data-box]')].map(width),
        rules: [...root.querySelectorAll('[data-fit-part^="rule:"]')].map(width),
        block: width(root.querySelector('[data-line-block=""]')!),
      };
    });
    // 4 + 60 + (4 + 9 + 28) + (4 + 9 + 80) + 4
    expect(at).toEqual({ boxes: [60, 80], rules: [1, 1], block: 202 });
  });

  it('a tool picked moves no tool; the chip is after the subject, before the view', async () => {
    const place = async (id: string) => (await buttons(id)).slice(0, 3).map((b) => b.left);
    expect(await place('chip')).toEqual(await place('path'));
    expect((await blocks('chip')).map((b) => b.name)).toEqual(['tools', 'options', 'chip', 'view']);
  });

  it('a menu opens under its tool; its choice changes the badge, and the tool after it stays', async () => {
    const before = await buttons('path');
    await page.hover('#path [data-line-block="tools"] button');
    await page.click('#path [role="menuitemradio"]:has-text("Group")');
    const after = await buttons('path');
    expect(after[0].name).toBe('Select: group');
    expect(after[1].left).toBe(before[1].left);
  });
});
