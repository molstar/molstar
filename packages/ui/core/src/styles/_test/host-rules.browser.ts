/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A page's rules for bare elements in Chromium (styles §9), by hand (`pnpm -C packages/ui/core test:browser`): cascade
// layers and `revert-layer` are a CSS engine's. The page is `host-rules.fixture.tsx`.

import { afterAll, beforeAll, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../_test/browser-page.js';
import type { HostRulesPage } from './host-rules.fixture.js';

declare const window: { hostRules: HostRulesPage };

let fixture: FixturePage;
beforeAll(async () => {
  fixture = await openFixture('host-rules', 'styles/_test/host-rules.fixture.tsx');
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const Page = `
  button, a { background: #c00; border: 4px solid #321; padding: 20px; font-size: 24px; text-transform: uppercase; }
  input { border: 3px solid red; height: 50px; width: 100%; font-size: 24px; }
  input[type=range] { padding: 12px; }
  svg { width: 100%; height: 80px; }
  label { display: block; margin: 20px; }
  * { box-sizing: content-box; margin: 3px; padding: 2px; }
  body { line-height: 3; letter-spacing: 4px; text-align: center; }
  div, span { line-height: 40px; margin: 9px; padding: 5px; letter-spacing: 2px; }`;

it('leave the UI’s elements as they are, and dress the page’s own; a rule for a class of the UI’s wins', async () => {
  const { page } = fixture;
  const before = await page.evaluate(() => window.hostRules.drawn());
  expect(before.length).toBeGreaterThan(4);
  await page.addStyleTag({ content: Page });
  expect(await page.evaluate(() => window.hostRules.drawn())).toEqual(before);
  const style = (selector: string, property: string) =>
    page.evaluate(([s, p]) => window.hostRules.style(s, p), [selector, property]);
  expect(await style('#own', 'padding-top')).toBe('20px');
  await page.addStyleTag({ content: '#ui .msui-swatches-colorTile { padding-top: 7px; }' });
  expect(await style('.msui-swatches-colorTile', 'padding-top')).toBe('7px');
});

it('a rule of one’s own for a class given to a component wins with its place, inline or by a variable', async () => {
  const { page } = fixture;
  const width = (css: string) =>
    page.evaluate(async (text) => {
      const sheet = document.head.appendChild(document.createElement('style'));
      sheet.textContent = text;
      const el = document.querySelector('#own-card button.mine')!;
      const w = getComputedStyle(el).getPropertyValue('outline-width');
      sheet.remove();
      return w;
    }, css);
  const own = await width('');
  // one class is lighter than what keeps a page's `button {}` out
  expect(await width('.mine { outline: 5px solid red; }')).toBe(own);
  expect(await width('#own-card .mine { outline: 5px solid red; }')).toBe('5px');
  expect(await width('div.mine .mine { outline: 5px solid red; }')).toBe('5px');
  expect(await width('.mine .mine { outline: 5px solid red; }')).toBe('5px');
  // a class of one's own on one's own element in the root is enough
  const { style } = await page.evaluate(() => {
    const sheet = document.head.appendChild(document.createElement('style'));
    sheet.textContent = '.mine { margin: 11px; --msui-control-height: 41px; }';
    const card = document.querySelector('#own-card')!;
    const tile = card.querySelector('button')!;
    const read = {
      margin: getComputedStyle(card).marginTop,
      variable: getComputedStyle(tile).getPropertyValue('--msui-control-height').trim(),
    };
    tile.style.outline = '6px solid red';
    const inline = getComputedStyle(tile).outlineWidth;
    tile.style.outline = '';
    sheet.remove();
    return { style: { ...read, inline } };
  });
  expect(style).toEqual({ margin: '11px', variable: '41px', inline: '6px' });
});
