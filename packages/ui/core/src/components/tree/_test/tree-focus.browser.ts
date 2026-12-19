/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A tree in Chromium (tree §1, styles §10, list §2, selection §1), by hand (`pnpm -C packages/ui/core test:browser`): a row's
// focus to the frame drawn at most a plain button's plus 4 ms (the medians of 20); a cut row's whole text on hover, an
// uncut one's none; a grouped list's head at the top while its group scrolls; Shift+↓ held through a virtual list keeps
// the focused row in view and ranges over the rows scrolled in; a row dragged to the tree's bottom edge scrolls the rows
// under it (tree §5), its release one move past the first window. The page is `tree-focus.fixture.tsx` (`openFixture`:
// built with Vite, loaded from `file://` in an installed Chromium). `tsconfig.browser.json` type-checks this tier (the
// package's excludes `_test`); `test:browser` runs it first.

import type { Page } from 'playwright';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('tree-focus', 'components/tree/_test/tree-focus.fixture.tsx');
  page = fixture.page;
  const ready = await page.evaluate(() => window.fixture.ready());
  expect(fixture.errors).toEqual([]);
  expect(ready).toBe(true);
});

afterAll(async () => {
  await fixture?.close();
});

describe('a tree in Chromium', () => {
  it('a row’s focus to the frame drawn: at most a plain button’s plus 4 ms (the medians of 20)', async () => {
    const r = await page.evaluate(() => window.fixture.focus(20));
    const round = (xs: number[]) => xs.map((x) => Math.round(x * 10) / 10);
    console.log(
      `focus to frame (ms, median of 20): button ${r.button.toFixed(2)}, tree row ${r.tree.toFixed(2)}, ` +
        `over ${(r.tree - r.button).toFixed(2)}\n  button ${round(r.buttons).join(' ')}\n  rows   ${round(r.rows).join(' ')}`,
    );
    expect(r.tree).toBeLessThanOrEqual(r.button + 4);
  });

  it('its menu closed over it, scrolled away from its member, gives the focus back and keeps the scroll', async () => {
    const row = await page.evaluate(() => window.fixture.menuAway('r0', 2000));
    const scrollTop = () => page.evaluate(() => window.fixture.treeView().scrollTop);
    expect(await page.evaluate(() => document.activeElement?.closest('[role="menu"]') !== null)).toBe(true);
    expect(await scrollTop()).toBe(2000);
    await page.keyboard.press('Escape');
    await page.evaluate(() => window.fixture.frame());
    await page.evaluate(() => window.fixture.frame());
    expect(await page.evaluate(() => window.fixture.treeFocus())).toBe(row);
    expect(await scrollTop()).toBe(2000);
    await page.evaluate(() => window.fixture.resetTree());
    await page.evaluate(() => window.fixture.frame());
  });

  it('a cut row shows its whole text on hover; an uncut one shows none', async () => {
    expect(await page.evaluate(() => window.fixture.isCut('r1'))).toBe(true);
    expect(await page.evaluate(() => window.fixture.isCut('r0'))).toBe(false);
    const label = '[data-tree-key="REF"] [data-tip-part]';
    await page.mouse.move(600, 790);
    await page.hover(label.replace('REF', 'r1'));
    await page.waitForTimeout(600);
    const whole = await page.evaluate(() => window.fixture.label('r1'));
    expect(await page.evaluate(() => window.fixture.tip())).toBe(whole);
    await page.mouse.move(600, 790);
    await page.waitForTimeout(400);
    await page.hover(label.replace('REF', 'r0'));
    await page.waitForTimeout(600);
    expect(await page.evaluate(() => window.fixture.tip())).toBeUndefined();
  });

  it('a grouped list’s head stays at the top while its group scrolls, and leaves with it', async () => {
    const top = await page.evaluate(() => window.fixture.scrollGrouped(0));
    expect(top.scrollTop).toBe(0);
    expect(Math.abs(top.headTop! - top.viewTop)).toBeLessThanOrEqual(1);
    const mid = await page.evaluate(() => window.fixture.scrollGrouped(120));
    expect(mid.scrollTop).toBe(120);
    expect(Math.abs(mid.headTop! - mid.viewTop)).toBeLessThanOrEqual(1);
    // past the first group (a head and 12 rows): its head is above the top, or out of the window
    const past = await page.evaluate(() => window.fixture.scrollGrouped(420));
    expect(past.scrollTop).toBe(420);
    if (past.headTop !== undefined) expect(past.headTop).toBeLessThan(past.viewTop - 1);
  });
});

describe('a tree’s move in Chromium', () => {
  it('a row dragged to the bottom edge scrolls the rows under a still pointer; its release is one move there', async () => {
    await page.evaluate(() => window.fixture.resetTree());
    const view = await page.evaluate(() => window.fixture.treeView());
    const row = (await page.locator('[data-tree-key="r2"] [role="treeitem"]').boundingBox())!;
    const x = row.x + 24;
    await page.mouse.move(x, row.y + row.height / 2);
    await page.mouse.down();
    // past the click slop, then into the edge band (24 px) and held there
    await page.mouse.move(x, row.y + row.height / 2 + 16, { steps: 4 });
    await page.mouse.move(x, view.bottom - 6, { steps: 8 });
    await page.waitForTimeout(500);
    const scrolled = await page.evaluate(() => window.fixture.treeView());
    // about 12 px a frame at the band's depth: half a second is well past 100 px
    expect(scrolled.scrollTop).toBeGreaterThan(view.scrollTop + 100);
    await page.mouse.up();
    const moves = await page.evaluate(() => window.fixture.moves());
    expect(moves).toHaveLength(1);
    const [, where, target] = /^r2→(before|after|into) r(\d+)$/.exec(moves[0])!;
    expect(where).toBeDefined();
    // the target is among the rows scrolled in, past those the viewport first showed
    const firstWindow = Math.ceil((view.bottom - view.top) / row.height);
    expect(Number(target)).toBeGreaterThan(firstWindow);
    await page.evaluate(() => window.fixture.resetTree());
  });
});

describe('a virtual list in Chromium', () => {
  it('Shift+↓ held through it keeps the focused row in view and ranges over the rows scrolled in', async () => {
    await page.click('#vlist [data-line="v0"]');
    expect((await page.evaluate(() => window.fixture.lineState())).members).toBe(1);
    const steps = 30;
    let worst = 0;
    await page.keyboard.down('Shift');
    // a held key: the first press, then repeats (Playwright sends `repeat` for a key already down)
    for (let i = 1; i <= steps; i++) {
      await page.keyboard.down('ArrowDown');
      await page.evaluate(() => window.fixture.frame());
      const s = await page.evaluate(() => window.fixture.lineState());
      expect(s.focused).toBe(`v${i}`);
      expect(s.members).toBe(i + 1);
      expect(s.contiguous).toBe(true);
      worst = Math.max(worst, s.outOfView);
    }
    await page.keyboard.up('ArrowDown');
    await page.keyboard.up('Shift');
    const end = await page.evaluate(() => window.fixture.lineState());
    console.log(
      `held Shift+↓ ×${steps}: focused ${end.focused}, members ${end.members}, scrollTop ${end.scrollTop}px, ` +
        `the focused row out of view at most ${worst}px, members drawn in view ${end.drawnInView}`,
    );
    expect(worst).toBe(0);
    expect(end.scrollTop).toBeGreaterThan(0);
    // every row in view (160 px of 24 px rows) is a member: the range covers the rows scrolled in
    expect(end.drawnInView).toBeGreaterThanOrEqual(6);
  });

  it('Tab into it rings the last member, scrolled away or not; Shift+Tab leaves it', async () => {
    // the members v0..v30 from the case before; the list scrolled back to its top (v30 out of view)
    await page.evaluate(() => {
      const list = document.querySelector<HTMLElement>('#vlist [role="listbox"]')!;
      let v: HTMLElement | null = list;
      while (v && getComputedStyle(v).overflowY !== 'auto' && getComputedStyle(v).overflowY !== 'scroll')
        v = v.parentElement;
      v!.scrollTop = 0;
    });
    await page.evaluate(() => window.fixture.frame());
    await page.focus('#before-vlist');
    await page.keyboard.press('Tab');
    await page.evaluate(() => window.fixture.frame());
    const s = await page.evaluate(() => window.fixture.lineState());
    console.log(`Tab into the list: focused ${s.focused}, out of view ${s.outOfView}px, members ${s.members}`);
    expect(s.focused).toBe('v30');
    expect(s.outOfView).toBe(0);
    await page.keyboard.press('Shift+Tab');
    expect(await page.evaluate(() => document.activeElement?.id)).toBe('before-vlist');
  });
});
