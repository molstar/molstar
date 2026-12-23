/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The card in Chromium (card §1, §2), by hand (`pnpm -C packages/ui/core test:browser`): at each corner and in the middle
// of the box it is in, clear of its edge, never past it; its body scrolls, its header stays. The page is
// `floating-card.fixture.tsx`.

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';

let fixture: FixturePage;
beforeAll(async () => {
  fixture = await openFixture('floating-card', 'components/card/_test/floating-card.fixture.tsx', {
    width: 800,
    height: 2200,
  });
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const read = (id: string) =>
  fixture.page.$eval(`[id="${id}"]`, (box) => {
    const b = box.getBoundingClientRect();
    const card = box.querySelector('[data-msui-card]')!;
    const c = card.getBoundingClientRect();
    const close = card.querySelector('button[aria-label="Close"]')!.getBoundingClientRect();
    const scroll = [...card.querySelectorAll('*')].filter(
      (e) => getComputedStyle(e).overflowY === 'auto' || getComputedStyle(e).overflowY === 'scroll',
    )[0];
    return {
      left: c.left - b.left,
      top: c.top - b.top,
      right: b.right - c.right,
      bottom: b.bottom - c.bottom,
      width: c.width,
      header: card.querySelector('header')!.getBoundingClientRect().height,
      closeIn: c.right - close.right,
      scrolls: !!scroll && scroll.scrollHeight > scroll.clientHeight + 1,
      room: getComputedStyle(card.parentElement!).pointerEvents,
    };
  });

describe('the card over the box it is in', () => {
  it('in a view over the content: in its corner, of its own size, not the view’s', async () => {
    const [left, top, width, height] = await fixture.page.$eval('#in-over', (box) => {
      const b = box.getBoundingClientRect();
      const c = box.querySelector('[data-msui-card]')!.getBoundingClientRect();
      return [c.left - b.left, c.top - b.top, c.width, c.height];
    });
    expect([left, top]).toEqual([8, 8]);
    expect(width).toBeCloseTo(233.6, 1);
    expect(height).toBeLessThan(100);
  });

  it.each(['top-left', 'top-right', 'bottom-left', 'bottom-right', 'center'])('%s', async (at) => {
    for (const body of ['short', 'long']) {
      const c = await read(`${at}-${body}`);
      const said = `${at} ${body}: ${JSON.stringify(c)}`;
      expect(c.width, said).toBeCloseTo(233.6, 1);
      expect(c.header, said).toBe(32);
      expect(c.closeIn, said).toBeGreaterThanOrEqual(4);
      expect(c.room, said).toBe('none');
      expect(c.scrolls, said).toBe(body === 'long');
      for (const side of ['left', 'top', 'right', 'bottom'] as const) {
        expect(c[side], said).toBeGreaterThanOrEqual(8);
        if (at.includes(side)) expect(c[side], said).toBe(8);
      }
      if (at === 'center') {
        expect(c.left, said).toBeCloseTo(c.right, 0);
        expect(c.top, said).toBeCloseTo(c.bottom, 0);
      }
    }
  });
});
