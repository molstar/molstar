/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The idle chrome in Chromium (stage §2, Idle), by hand (`pnpm -C packages/ui/core test:browser`): the story's card playing,
// its chrome faded all at once while the caption stays in its place; Tab lands in the chrome and ends idle; a touch
// ends it and does only that. The page is `stage-card.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';
import type { StageCardPage } from './stage-card.fixture.js';

declare const window: { stageCard: StageCardPage };

let fixture: FixturePage;
let page: Page;
const Stage = '#playing [data-msui-stage]';

beforeAll(async () => {
  fixture = await openFixture('stage-idle', 'stage/_test/stage-card.fixture.tsx', { width: 1100, height: 1900 });
  page = fixture.page;
});
beforeEach(async () => {
  await page.reload();
  await page.evaluate(() => window.stageCard.ready());
  // the pointer away from every stage, and the steps' own turn not counted
  await page.mouse.move(1090, 1890);
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const idle = () => page.$eval(Stage, (el) => el.hasAttribute('data-idle'));
const waitIdle = async () => {
  await page.waitForFunction((s) => document.querySelector(s)?.hasAttribute('data-idle'), Stage, { timeout: 3000 });
  await page.waitForTimeout(400);
};
/** Each block's opacity and top, as drawn. */
const drawn = () =>
  page.$eval(Stage, (root) =>
    [...root.querySelectorAll('[data-line-segment], [data-stage-block], [data-stage-card], [role="toolbar"]')]
      .filter((el) => !el.parentElement?.closest('[data-line-segment], [role="toolbar"]'))
      .map((el) => {
        const name = el.hasAttribute('data-stage-card') ? 'card' : el.hasAttribute('data-stage-block') ? 'deck' : 'bar';
        let o = 1;
        for (let e: Element | null = el; e && e !== root; e = e.parentElement) o *= Number(getComputedStyle(e).opacity);
        return { name, opacity: o, top: Math.round(el.getBoundingClientRect().top) };
      }),
  );

describe('the idle chrome in Chromium', () => {
  it('all of it fades at once and takes no pointer; the caption stays in its place; a move brings it back', async () => {
    const before = await drawn();
    await waitIdle();
    const after = await drawn();
    expect(after.length).toBe(before.length);
    expect(after.length).toBeGreaterThan(0);
    for (const [i, b] of after.entries()) {
      expect.soft([b.name, b.top], b.name).toEqual([b.name, before[i].top]);
      expect.soft([b.name, b.opacity], b.name).toEqual([b.name, b.name === 'card' ? 1 : 0]);
    }
    const box = (await (await page.$(`${Stage} [data-stage-block]`))!.boundingBox())!;
    expect(
      await page.evaluate(
        ([x, y]) => document.elementFromPoint(x, y)?.closest('[data-stage-block]') ?? null,
        [box.x + 10, box.y + 10],
      ),
    ).toBeNull();
    await page.mouse.move(400, (await (await page.$(Stage))!.boundingBox())!.y + 200, { steps: 2 });
    expect(await idle()).toBe(false);
  });

  it('Tab lands in the chrome while it is idle, and ends it', async () => {
    await page.focus(`${Stage} [data-msui-stage-canvas]`);
    await waitIdle();
    await page.keyboard.press('Tab');
    const at = await page.evaluate((s) => {
      const a = document.activeElement;
      return [
        !!a?.closest(s),
        a?.hasAttribute('data-msui-stage-canvas'),
        a?.matches(':focus-visible'),
        a?.outerHTML.slice(0, 80),
      ];
    }, Stage);
    expect(at.slice(0, 3)).toEqual([true, false, true]);
    expect(await idle()).toBe(false);
    // the keyboard's focus in the chrome keeps it awake
    await page.waitForTimeout(1600);
    expect(await idle()).toBe(false);
  });

  it('a touch that ends it does only that: the button under it is not pressed', async () => {
    // a page of its own with touch: the fixture as it is
    const touch = await page
      .context()
      .browser()!
      .newContext({ hasTouch: true, viewport: { width: 1100, height: 1900 } });
    const page2 = await touch.newPage();
    try {
      await page2.goto(page.url());
      await page2.evaluate(() => window.stageCard.ready());
      const cdp = await page2.context().newCDPSession(page2);
      await page2.waitForFunction((s) => document.querySelector(s)?.hasAttribute('data-idle'), Stage, {
        timeout: 3000,
      });
      const play = (await (await page2.$(`${Stage} [data-stage-block] button`))!.boundingBox())!;
      const tap = async () => {
        await cdp.send('Input.dispatchTouchEvent', {
          type: 'touchStart',
          touchPoints: [{ x: play.x + 14, y: play.y + 14 }],
        });
        await cdp.send('Input.dispatchTouchEvent', { type: 'touchEnd', touchPoints: [] });
        await page2.waitForTimeout(100);
      };
      const playing = () => page2.$eval(`${Stage} [data-stage-block] button`, (b) => b.getAttribute('aria-label'));
      expect(await playing()).toBe('Pause');
      await tap();
      expect(await playing()).toBe('Pause');
      expect(await page2.$eval(Stage, (el) => el.hasAttribute('data-idle'))).toBe(false);
      await tap();
      expect(await playing()).toBe('Play');
    } finally {
      await touch.close();
    }
  });
});
