/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage's card in Chromium (stage §2, The card), by hand (`pnpm -C packages/ui/core test:browser`): under the line and a
// deck as the line's blocks, its long text in the room above the bottom row, folded at first on a compact stage, and an
// Escape in a reorder inside it the drag's. The page is `stage-card.fixture.tsx` (`openFixture`).

import type { Page } from 'playwright';
import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';
import type { StageCardPage } from './stage-card.fixture.js';

declare const window: { stageCard: StageCardPage };

let fixture: FixturePage;
let page: Page;

beforeAll(async () => {
  fixture = await openFixture('stage-card', 'stage/_test/stage-card.fixture.tsx', { width: 1100, height: 1900 });
  page = fixture.page;
});
beforeEach(async () => {
  await page.reload();
  await page.evaluate(() => window.stageCard.ready());
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const blocks = async (id: string) => {
  const all = await page.evaluate((id) => window.stageCard.blocks(id), id);
  console.log(
    `${id}: ${all.map((b) => `${b.name} ${b.left.toFixed(0)}-${b.right.toFixed(0)}, ${b.top.toFixed(1)}-${b.bottom.toFixed(1)}`).join(' | ')}`,
  );
  return all;
};
const card = (id: string) => `#${id} [data-msui-card]`;
const open = (id: string) => page.$$eval(card(id), (els) => els.length === 1);

describe('the stage’s card in Chromium', () => {
  it.each(['plain', 'deck', 'long', 'compact'])(
    '%s: one column under the line, 8 apart, one edge, no shadow cut',
    async (id) => {
      const all = (await blocks(id)).filter((b) => b.name !== 'corner');
      const [line] = all;
      const column = all.filter((b) => b.name === 'deck' || b.name === 'card');
      expect(column.at(-1)?.name).toBe('card');
      let above = line;
      for (const b of column) {
        expect.soft([b.name, b.left, b.nested], b.name).toEqual([b.name, line.left, false]);
        expect.soft(b.top - above.bottom, `${b.name} under ${above.name}`).toBeCloseTo(8, 1);
        // the deck is the line's block; the card's edge, shadow and ground are a window's (card §1)
        expect.soft(b.radius, b.name).toEqual(line.radius);
        if (b.name === 'deck') expect.soft([b.shadow, b.background]).toEqual([line.shadow, line.background]);
        expect.soft(b.room, `${b.name}'s shadow`).toBeGreaterThanOrEqual(8);
        if (b.name === 'deck') expect.soft(b.height).toBe(36);
        above = b;
      }
    },
  );

  it('its width is a share of the stage; a long text scrolls in the room above the bottom row', async () => {
    const plain = (await blocks('plain')).find((b) => b.name === 'card')!;
    expect(plain.right - plain.left).toBe(320);
    const all = await blocks('long');
    const long = all.find((b) => b.name === 'card')!;
    const corner = all.find((b) => b.name === 'corner')!;
    expect(corner.top - long.bottom).toBeCloseTo(8, 0);
    const body = await page.$eval(`${card('long')} [tabindex="0"]`, (el) => [el.clientHeight, el.scrollHeight]);
    expect(body[1]).toBeGreaterThan(body[0]);
    // reached by the keyboard, and scrolled by it
    await page.focus(`${card('long')} [tabindex="0"]`);
    await page.keyboard.press('PageDown');
    await page.waitForTimeout(300);
    expect(await page.$eval(`${card('long')} [tabindex="0"]`, (el) => el.scrollTop)).toBeGreaterThan(0);
    // another step is read from its start
    await page.click(`${card('long')} button[aria-label="Next"]`);
    await page.waitForTimeout(50);
    expect(await page.$eval(`${card('long')} [tabindex="0"]`, (el) => el.scrollTop)).toBe(0);
  });

  it('compact, it starts as its title alone; unfolded and folded by its button', async () => {
    const height = async () => (await blocks('compact')).find((b) => b.name === 'card')!.height;
    expect(await height()).toBe(32);
    await page.click(`${card('compact')} button[aria-label="Unfold"]`);
    expect(await height()).toBeGreaterThan(100);
    await page.click(`${card('compact')} button[aria-label="Fold"]`);
    expect(await height()).toBe(32);
    expect(await page.$eval(card('compact'), (el) => el.querySelectorAll('button:not([hidden] *)').length)).toBe(2);
  });

  it('Escape in a reorder inside it cancels the drag and leaves it open; the next one is the app’s', async () => {
    const first = await (await page.$('#plain [data-id="First"]'))!.boundingBox();
    const at = { x: first!.x + first!.width / 2, y: first!.y + first!.height / 2 };
    await page.mouse.move(at.x, at.y);
    await page.mouse.down();
    await page.mouse.move(at.x + 120, at.y, { steps: 5 });
    expect(await page.$$eval('#plain [data-drop]', (els) => els.length)).toBe(1);
    await page.keyboard.press('Escape');
    expect(await page.$$eval('#plain [data-drop], #plain [data-dragging]', (els) => els.length)).toBe(0);
    await page.mouse.up();
    expect(await open('plain')).toBe(true);
    expect(await page.$$eval('#plain [data-card-order] [data-id]', (els) => els.map((e) => e.textContent))).toEqual([
      'First',
      'Second',
      'Third',
    ]);
    await page.keyboard.press('Escape');
    expect(await open('plain')).toBe(false);
  });

  it('closed from the keyboard, the focus goes to the canvas', async () => {
    await page.focus(`${card('plain')} button[aria-label="Close"]`);
    await page.keyboard.press('Enter');
    expect(await open('plain')).toBe(false);
    expect(await page.evaluate(() => document.activeElement?.hasAttribute('data-msui-stage-canvas'))).toBe(true);
  });
});
