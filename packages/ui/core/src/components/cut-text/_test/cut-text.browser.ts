/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Cut text as Chromium draws it (styles §10), by hand (`pnpm -C packages/ui/core test:browser`): each case's box beside
// the same box with the expected words written out, the same to the pixel. The page is `cut-text.fixture.tsx`.

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { type FixturePage, openFixture } from '../../../_test/browser-page.js';
import type { Shown } from './cut-text.fixture.js';

let fixture: FixturePage;
beforeAll(async () => {
  fixture = await openFixture('cut-text', 'components/cut-text/_test/cut-text.fixture.tsx', {
    width: 800,
    height: 200,
  });
  expect(fixture.errors).toEqual([]);
});
afterAll(async () => {
  await fixture?.close();
});

const settled = () =>
  fixture.page.evaluate(() => new Promise((d) => requestAnimationFrame(() => requestAnimationFrame(d))));

/** The width (px) of some words here, so a case says what fits by its words, whatever the machine's font. */
const width = (text: string, dir?: 'rtl') =>
  fixture.page.evaluate(
    ([text, dir]) => {
      const el = document.createElement('span');
      el.dir = dir ?? '';
      el.style.cssText = 'white-space: nowrap; position: absolute';
      el.textContent = text!;
      document.querySelector('.msui-root')!.append(el);
      const w = el.getBoundingClientRect().width;
      el.remove();
      return Math.ceil(w);
    },
    [text, dir] as const,
  );

async function same(s: Shown) {
  await fixture.page.evaluate((s) => (window as unknown as { show(s: Shown): void }).show(s), s);
  await settled();
  const cut = await fixture.page.locator('#cut').screenshot();
  const expected = await fixture.page.locator('#expected').screenshot();
  expect(cut.equals(expected), JSON.stringify(s)).toBe(true);
}

const Name = 'Hemoglobin subunit alpha, chain A';

describe('a text in its box', () => {
  it.each([
    ['whole where it fits', Name, Name],
    ['after a whole word', Name, 'Hemoglobin subunit…'],
    ['before a comma', Name, 'Hemoglobin subunit alpha…'],
    ['inside its first word', Name, 'Hemogl…'],
    ['one word, inside it', 'Supercalifragilistic', 'Supercali…'],
    ['a script without spaces', '表示構造解析結果', '表示構造…'],
    ['marks stay on their letter', 'e\u0301e\u0301e\u0301e\u0301e\u0301e\u0301', 'e\u0301e\u0301e\u0301…'],
    ['an emoji of several parts stays whole', '👩‍👩‍👧‍👦👩‍👩‍👧‍👦👩‍👩‍👧‍👦👩‍👩‍👧‍👦', '👩‍👩‍👧‍👦👩‍👩‍👧‍👦…'],
    ['a number stays with its unit', 'Within 12\u00a0Å of it', 'Within…'],
  ])('%s', async (_, name, drawn) => {
    // as wide as what is expected, and as the least that would let one more in
    const w = await width(drawn);
    await same({ name, drawn: [drawn], width: w });
    await same({ name, drawn: [drawn], width: w + 2 });
  });

  it('right to left: cut at its own end, in a page of either direction', async () => {
    const name = 'שלום עולם זה שם ארוך';
    for (const dir of [undefined, 'rtl'] as const) {
      // the mark on the name's side of a page the other way
      const drawn = 'שלום עולם…\u200f';
      await same({ name, drawn: [drawn], width: (await width(drawn, dir)) + 1, ...(dir ? { dir } : {}) });
    }
  });
});

describe('a name and what trails it', () => {
  const trails = '3 chains, one ligand';
  it('all; the trail at a word; the name alone, whole, unmarked; then the name cut', async () => {
    const name = await width('HEM 201 A');
    const at = async (t: string) => name + 4 + (await width(t));
    await same({ name: 'HEM 201 A', trails, width: await at(trails), drawn: ['HEM 201 A', trails] });
    await same({ name: 'HEM 201 A', trails, width: await at('3 chains…'), drawn: ['HEM 201 A', '3 chains…'] });
    await same({ name: 'HEM 201 A', trails, width: name + 8, drawn: ['HEM 201 A'] });
    await same({ name: 'HEM 201 A', trails, width: name, drawn: ['HEM 201 A'] });
    await same({ name: 'HEM 201 Alpha', trails, width: await width('HEM 201…'), drawn: ['HEM 201…'] });
  });

  it('what is not text goes whole', async () => {
    const all = (await width('Body')) + 4 + (await width('Style'));
    await same({ name: 'Body', kind: 'Style', width: all, drawn: ['Body', 'Style'] });
    await same({ name: 'Body', kind: 'Style', width: all - 2, drawn: ['Body'] });
  });
});

it('a resize is followed with no script', async () => {
  const { page } = fixture;
  await page.evaluate((s) => (window as unknown as { show(s: Shown): void }).show(s), {
    name: Name,
    drawn: ['Hemoglobin subunit…'],
    width: 400,
  } satisfies Shown as Shown);
  const w = await width('Hemoglobin subunit…');
  await page.evaluate((w) => {
    for (const id of ['cut', 'expected']) document.getElementById(id)!.style.width = `${w}px`;
  }, w);
  await settled();
  const shot = (id: string) => page.locator(id).screenshot();
  expect((await shot('#cut')).equals(await shot('#expected'))).toBe(true);
});

it('a font that comes late: both cuts are drawn for it, as if it had been there', async () => {
  const { page } = fixture;
  // a real font file, a wider one, held back until the text is drawn without it
  const file = readFileSync(
    resolve(import.meta.dirname, '../../../../../../../cli/seq-render/fonts/LiberationMono-Regular.ttf'),
  );
  let arrive = () => {};
  const held = new Promise<void>((done) => {
    arrive = done;
  });
  await page.route('https://late.test/late.ttf', async (route) => {
    await held;
    await route.fulfill({ body: file, contentType: 'font/ttf', headers: { 'access-control-allow-origin': '*' } });
  });
  const draw = async () => {
    await page.evaluate(
      (name) => (window as unknown as { both(name: string, width: number): void }).both(name, 130),
      Name,
    );
    await settled();
  };
  const now = async () => ({
    end: await page.locator('#end').screenshot(),
    middle: await page.locator('#middle').screenshot(),
    words: await page.locator('#middle > span').getAttribute('data-cut'),
  });
  const css = (text: string) => page.addStyleTag({ content: text }).then(() => {});
  // the page's font named from the start, its file not there yet
  await css(':root, .msui-root { --msui-font-sans: Late, sans-serif; font-family: var(--msui-font-sans) }');
  await draw();
  const before = await now();
  await css('@font-face { font-family: Late; src: url(https://late.test/late.ttf); font-display: swap }');
  // drawn without it while it is on its way (a picture would wait for it)
  await draw();
  expect(await page.evaluate(() => document.fonts.status)).toBe('loading');
  expect(await page.locator('#middle > span').getAttribute('data-cut')).toBe(before.words);
  arrive();
  await page.evaluate(() => document.fonts.ready);
  await settled();
  const after = await now();
  // drawn anew, with the font there
  await draw();
  const fresh = await now();
  expect(after.words).not.toBe(before.words);
  expect(after.words).toBe(fresh.words);
  for (const cut of ['end', 'middle'] as const) {
    expect(after[cut].equals(before[cut]), cut).toBe(false);
    expect(after[cut].equals(fresh[cut]), cut).toBe(true);
  }
  expect(fixture.errors).toEqual([]);
});

it('a reader hears it whole, once', async () => {
  await fixture.page.evaluate((s) => (window as unknown as { show(s: Shown): void }).show(s), {
    name: Name,
    drawn: ['x'],
    width: 60,
  } as Shown);
  await settled();
  const said = await fixture.page.locator('#cut').ariaSnapshot();
  expect(said).toContain(Name);
  expect(said.split('Hemoglobin')).toHaveLength(2);
  expect(said).not.toContain('…');
});
