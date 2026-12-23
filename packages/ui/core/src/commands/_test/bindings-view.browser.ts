/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The list of keys and gestures in Chromium (commands §6.6, Bindings alone), by hand
// (`pnpm -C packages/ui/core test:browser`): what a binding does keeps its words whole at every width and in both
// directions, its ways beside it or below it, nothing past the list. The page is `bindings-view.fixture.tsx`.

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
