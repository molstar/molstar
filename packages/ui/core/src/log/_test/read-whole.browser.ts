/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What is said whole in Chromium (log §3, An entry whole; status §2, It wraps), by hand (`pnpm -C packages/ui/core
// test:browser`): a log's entry and a long message, by mouse, by touch and by keyboard. The page is
// `read-whole.fixture.tsx` (`openFixture`).

import { join } from 'node:path';
import type { Page } from 'playwright';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('read-whole', 'log/_test/read-whole.fixture.tsx', { width: 760, height: 360 });
  page = fixture.page;
});
afterAll(async () => {
  await fixture?.close();
});
const settled = () => page.waitForTimeout(150);
beforeEach(async () => {
  await page.evaluate(() => {
    window.readWhole.log.read(undefined);
    window.readWhole.status.dismiss();
    (document.activeElement as HTMLElement | null)?.blur();
  });
  await page.mouse.move(1, 1);
  await settled();
});

const picture = (name: string) =>
  process.env.MOLSTAR_BROWSER_OUT ? page.screenshot({ path: join(fixture.out, `${name}.png`) }) : undefined;
const failed = '[data-log-entry][data-kind="error"]';
const box = async (selector: string) => (await page.locator(selector).first().boundingBox())!;
const whole = () => page.locator('[data-log-whole]');
/** The row is inside the list's own box, above what is read. */
const rowShown = async (selector: string) => {
  const row = await box(selector);
  const under = await box('[data-log-whole]');
  return row.y + row.height <= under.y + 0.5;
};

describe('an entry read whole', () => {
  it('its details end clear of its action', async () => {
    const text = await box(`${failed} [data-tip-part] + [data-tip-part]`);
    const retry = await box(`${failed} button:text("Retry")`);
    await picture('row');
    expect(retry.x - (text.x + text.width)).toBeGreaterThanOrEqual(8);
  });

  it('by mouse: its text keeps its tip; a press opens it, wrapped, inside the panel, its row in view', async () => {
    const text = page.locator(`${failed} [data-tip-part]`).first();
    await text.click();
    await settled();
    expect(await whole().textContent()).toContain('is gone');
    await picture('entry');
    const over = await whole().evaluate((el) => el.scrollWidth - el.clientWidth);
    expect(over).toBeLessThanOrEqual(0);
    expect(await rowShown(failed)).toBe(true);
    // new entries do not take the row away while it is read
    await page.evaluate(() => {
      for (let i = 0; i < 30; i++) window.readWhole.log.write({ text: `Later ${i}` });
    });
    await settled();
    expect(await rowShown(failed)).toBe(true);
  });

  it('by keyboard: Tab to the list, the arrows past its window, Enter, Escape', async () => {
    // scrolled away from the row Tab would come to: one that is there takes it
    await page.locator('#log input').focus();
    await page.keyboard.press('Tab');
    const at = () =>
      page.evaluate(
        () => (document.activeElement?.closest('[data-log-entry]') as HTMLElement | null)?.dataset.logEntry,
      );
    expect(await page.evaluate(() => document.activeElement?.getAttribute('aria-expanded'))).toBe('false');
    await page.keyboard.press('Home');
    expect(await at()).toBe('1');
    await page.keyboard.press('Enter');
    await settled();
    expect(await whole().textContent()).toContain('Read note 0');
    await page.keyboard.press('ArrowDown');
    expect(await whole().textContent()).toContain('Read note 1');
    await picture('keyboard');
    // on to what is read, and back out of it to its row
    await page.keyboard.press('Tab');
    expect(await page.evaluate(() => !!document.activeElement?.closest('[data-log-whole]'))).toBe(true);
    await page.keyboard.press('Escape');
    expect(await whole().count()).toBe(0);
    expect(await at()).toBe('2');
  });
});

describe('a long message', () => {
  const post = (times: number) =>
    page.evaluate((n) => {
      window.readWhole.status.post(
        `The notes could not be read. ${'The archive does not answer. '.repeat(n)}`,
        'error',
        {
          actions: [{ label: 'Retry', icon: 'refresh-cw', run: () => {} }],
        },
      );
    }, times);
  const words = () =>
    page.locator('#line [data-tip-part]').evaluate((el) => ({
      lines: Math.round(el.clientHeight / Number.parseFloat(getComputedStyle(el).lineHeight)),
      cut: el.scrollHeight > el.clientHeight + 1,
      past: el.closest('#line')!.scrollWidth - el.closest('#line')!.clientWidth,
    }));

  it('wraps, whole; the short one is a row high', async () => {
    await page.evaluate(() => void window.readWhole.status.post('Read', 'success'));
    await settled();
    expect((await box('#line [data-kind]')).height).toBe(24);
    await post(1);
    await settled();
    await picture('message');
    const w = await words();
    expect(w.lines).toBeGreaterThan(1);
    expect(w.cut).toBe(false);
    expect(w.past).toBeLessThanOrEqual(0);
  });

  it('past three lines it is cut, its tip whole by mouse and keyboard; a press reads it whole in the log', async () => {
    await post(8);
    await settled();
    expect(await words()).toMatchObject({ lines: 3, cut: true });
    const body = page.locator('#line [data-kind] button').first();
    await body.hover();
    await page.mouse.move(420, 320);
    await body.hover();
    await page.waitForTimeout(500);
    const tip = () => page.locator('[role="tooltip"]').textContent();
    expect((await tip())!.length).toBeGreaterThan(200);
    await picture('message-tip');
    await page.mouse.move(1, 1);
    await body.click();
    await settled();
    expect(await whole().textContent()).toContain('The archive does not answer. The archive');
    await picture('message-read');
  });
});

describe('by touch', () => {
  it('a tap reads an entry; a tap on a task tells it', async () => {
    const context = await page
      .context()
      .browser()!
      .newContext({ hasTouch: true, viewport: { width: 760, height: 360 } });
    const touch = await context.newPage();
    await touch.goto(page.url());
    await touch.locator(`${failed} [data-tip-part]`).first().tap();
    await expect.poll(() => touch.locator('[data-log-whole]').count()).toBe(1);
    await touch.locator('[data-log-whole] button[aria-label="Close"]').tap();
    await expect.poll(() => touch.locator('[data-log-whole]').count()).toBe(0);
    await touch.evaluate(() => window.readWhole.status.putTask({ id: 'read', label: 'Reading notes', progress: 0.4 }));
    await touch.locator('[data-task="read"]').getByText('Reading notes').tap();
    expect(await touch.evaluate(() => window.readWhole.tasks)).toEqual(['read']);
    if (process.env.MOLSTAR_BROWSER_OUT) await touch.screenshot({ path: join(fixture.out, 'touch.png') });
    await context.close();
  });
});
