/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The list of keys and gestures in Chromium (commands §6.6, Bindings alone), by hand
// (`pnpm -C packages/ui/core test:browser`): what a binding does keeps its words whole at every width and in both
// directions, its ways beside it or below it, nothing past the list; a combination of keys reads left to right in both,
// here and in a tip, a caption and a menu (keys §1). The page is `bindings-view.fixture.tsx`.

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';

let fixture: FixturePage;
beforeAll(async () => {
  fixture = await openFixture('bindings-view', 'commands/_test/bindings-view.fixture.tsx', {
    width: 800,
    height: 2400,
  });
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

/** Each row: the words of its name cut over lines, how far it or its ways reach past the list, the ways below the name. */
const read = (id: string) =>
  fixture.page.$eval(`[id="${id}"]`, (box) => {
    const b = box.getBoundingClientRect();
    return [...box.querySelectorAll('dt')].map((dt) => {
      const text = dt.firstChild as Text;
      const cut = [...text.data.matchAll(/\S+/g)].filter((m) => {
        const r = document.createRange();
        r.setStart(text, m.index);
        r.setEnd(text, m.index + m[0].length);
        return new Set([...r.getClientRects()].map((x) => Math.round(x.top))).size > 1;
      });
      const dd = dt.nextElementSibling!;
      const parts = [dt, dd, ...dd.children].map((x) => x.getBoundingClientRect());
      return {
        cut: cut.map((m) => m[0]),
        past: Math.max(0, ...parts.map((p) => Math.max(b.left - p.left, p.right - b.right))),
        below: dd.getBoundingClientRect().top >= dt.getBoundingClientRect().bottom,
      };
    });
  });

describe('the names of the keys and gestures', () => {
  it.each(['ltr', 'rtl'])('keep their words whole, the ways beside or below: %s', async (dir) => {
    for (const width of [180, 220, 280, 340])
      for (const [i, row] of (await read(`${dir}-${width}`)).entries()) {
        const said = `${width}: ${JSON.stringify(row)}`;
        expect(row.cut, said).toEqual([]);
        expect(row.past, said).toBe(0);
        // a narrow list: many ways below, the one arrow of the last row still beside its name
        if (i === 0 || i === 3) expect(row.below, said).toBe(i === 0 && width < 260);
      }
  });
});

/** The characters of an element's text as they stand on the page, left to right. */
const seen = (selector: string) =>
  fixture.page.$eval(selector, (el) => {
    const at: [number, string][] = [];
    const walk = document.createTreeWalker(el, NodeFilter.SHOW_TEXT);
    for (let n = walk.nextNode() as Text | null; n; n = walk.nextNode() as Text | null)
      for (let i = 0; i < n.data.length; i++) {
        const r = document.createRange();
        r.setStart(n, i);
        r.setEnd(n, i + 1);
        at.push([r.getBoundingClientRect().left, n.data[i]]);
      }
    return at
      .sort((a, b) => a[0] - b[0])
      .map((x) => x[1])
      .join('');
  });

describe('a combination of keys, right to left', () => {
  it('its caps stand in the order they are pressed, its row mirrored', async () => {
    const caps = await fixture.page.$$eval('[id="rtl-340"] kbd:has(> kbd + kbd)', (all) =>
      all.map((keys) =>
        [...keys.children]
          .sort((a, b) => a.getBoundingClientRect().left - b.getBoundingClientRect().left)
          .map((k) => k.textContent)
          .join(' '),
      ),
    );
    expect(caps).toEqual(['Shift Wheel', 'Space Drag', 'Shift Click', '⌘ Wheel']);
    const [name, ways] = await fixture.page.$eval('[id="rtl-340"] dl', (dl) =>
      ['dt:last-of-type', 'dd:last-of-type'].map((s) => dl.querySelector(s)!.getBoundingClientRect().left),
    );
    expect(name).toBeGreaterThan(ways);
  });

  it('in a tip, a caption and a menu, at the row’s end', async () => {
    const { page } = fixture;
    await page.hover('#tipped');
    await page.waitForSelector('#keys-rtl [role="tooltip"]:not([hidden])');
    expect(await seen('#keys-rtl [role="tooltip"]')).toContain('⌥←');
    expect(
      await page.$eval('#keys-rtl [data-key-hint]', (el) => {
        const { direction, unicodeBidi } = getComputedStyle(el, '::before');
        return [direction, unicodeBidi];
      }),
    ).toEqual(['ltr', 'isolate']);
    await page.click('#tipped');
    const row = '#keys-rtl [role="menuitem"]';
    await page.waitForSelector(`${row} kbd`);
    expect(await seen(`${row} kbd`)).toMatch(/^(⌥|Alt\+)←$/);
    // the short key at the row's end as the long one under it, not beside its name
    const ends = await page.$$eval(`${row} kbd`, (all) =>
      all.map((k) => {
        const r = document.createRange();
        r.selectNodeContents(k);
        return Math.round(r.getBoundingClientRect().left);
      }),
    );
    expect(ends[0]).toBe(ends[1]);
  });
});
