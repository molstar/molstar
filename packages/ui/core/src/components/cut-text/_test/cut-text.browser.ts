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

/** A text at the edge its host gives it, whole and cut. */
async function aligned(page: FixturePage['page'], align: string) {
  for (const [drawn, w] of [
    [Name, 400],
    ['Hemoglobin subunit…', (await width('Hemoglobin subunit…')) + 8],
  ] as const) {
    await page.evaluate(
      ([s, align]) => {
        (window as unknown as { show(s: Shown): void }).show(s);
        document.getElementById('cut')!.style.textAlign = align;
        const el = document.getElementById('expected')!;
        el.style.display = 'block';
        el.style.textAlign = align;
        (el.firstElementChild as HTMLElement).style.cssText = '';
      },
      [{ name: Name, drawn: [drawn], width: w } as Shown, align] as const,
    );
    await page.evaluate(() => new Promise((d) => requestAnimationFrame(() => requestAnimationFrame(d))));
    const cut = await page.locator('#cut').screenshot();
    expect(cut.equals(await page.locator('#expected').screenshot()), `${align} ${drawn}`).toBe(true);
  }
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
    ['a script without spaces, its first word', '表示構造解析結果', '表…'],
    ['Thai, at a word', 'การวิเคราะห์โครงสร้างโปรตีน', 'การวิเคราะห์…'],
    ['Korean with Latin in a word', '구조 1CBS의 해석', '구조…'],
    ['Korean, at a space', '헤모글로빈 단백질 구조 분석', '헤모글로빈 단백질…'],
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

it('an underline of its host is the drawn words’, in its own ink, none past the cut', async () => {
  const { page } = fixture;
  const w = (await width('Hemoglobin subunit…')) + 30;
  await page.evaluate(
    (s) => {
      (window as unknown as { show(s: Shown): void }).show(s);
      for (const el of document.querySelectorAll<HTMLElement>('#cut [data-words], #expected > span')) {
        el.style.textDecoration = 'underline 1px rgb(200, 0, 0)';
        el.style.textUnderlineOffset = '1px';
      }
    },
    { name: Name, drawn: ['Hemoglobin subunit…'], width: w } as Shown,
  );
  await settled();
  // where the red is, in each (the browsers draw a run's end by a part of a pixel)
  const red = async (id: string) => {
    const png = (await page.locator(id).screenshot()).toString('base64');
    return page.evaluate(async (png) => {
      const image = await createImageBitmap(await (await fetch(`data:image/png;base64,${png}`)).blob());
      const canvas = new OffscreenCanvas(image.width, image.height);
      const context = canvas.getContext('2d')!;
      context.drawImage(image, 0, 0);
      const { data } = context.getImageData(0, 0, image.width, image.height);
      const box = { left: Infinity, right: -1, top: Infinity, bottom: -1 };
      for (let i = 0; i < data.length; i += 4) {
        if (data[i] < 180 || data[i + 1] > 60 || data[i + 2] > 60) continue;
        const x = (i / 4) % image.width;
        const y = Math.floor(i / 4 / image.width);
        box.left = Math.min(box.left, x);
        box.right = Math.max(box.right, x);
        box.top = Math.min(box.top, y);
        box.bottom = Math.max(box.bottom, y);
      }
      return box;
    }, png);
  };
  const drawn = await red('#cut');
  const expected = await red('#expected');
  expect(drawn.right).toBeGreaterThan(0);
  expect(Math.abs(drawn.right - expected.right)).toBeLessThan(2);
  expect({ ...drawn, right: 0 }).toEqual({ ...expected, right: 0 });
});

describe.each(['end'] as const)('a host that aligns %s', (align) => {
  it('it stands at the edge the host gives it, whole or cut', async () => {
    await aligned(fixture.page, align);
  });
});

it('forced colors: the words once', async () => {
  await fixture.page.emulateMedia({ forcedColors: 'active' });
  try {
    const drawn = 'Hemoglobin subunit…';
    await same({ name: Name, drawn: [drawn], width: await width(drawn) });
    const cut = 'HEM 201 A';
    const w = (await width(cut)) + 4 + (await width('3 chains…'));
    await same({ name: cut, trails: '3 chains, one ligand', width: w, drawn: [cut, '3 chains…'] });
  } finally {
    await fixture.page.emulateMedia({ forcedColors: null });
  }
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

it('what trails and fits stands at the end where its header puts it, after the title where it does not', async () => {
  const { page } = fixture;
  await page.evaluate(() => (window as unknown as { headers(width: number): void }).headers(300));
  await settled();
  const places = await page.evaluate(() =>
    [...document.querySelectorAll('#headers button')].map((b) => {
      const at = (el: Element) => {
        const range = document.createRange();
        range.selectNodeContents(el);
        return range.getBoundingClientRect();
      };
      const words = [...b.querySelectorAll('[data-words] > span')];
      const chevron = b.querySelector('svg')!.getBoundingClientRect();
      const [title, count] = words.map(at);
      return { afterTitle: count.left - title.right, toChevron: chevron.left - count.right };
    }),
  );
  const [well, flat, concise] = places;
  for (const p of [well, flat]) {
    expect(p.toChevron).toBeGreaterThanOrEqual(0);
    expect(p.toChevron).toBeLessThan(16);
  }
  expect(concise.afterTitle).toBeLessThan(40);
});

it('a button’s caption, cut, starts at its icon', async () => {
  const { page } = fixture;
  await page.evaluate(() => (window as unknown as { caption(): void }).caption());
  await settled();
  const drawn = await page.evaluate(() => {
    const s = getComputedStyle(document.querySelector('#caption [data-words]')!, '::after');
    return { display: s.display, align: s.textAlign };
  });
  expect(drawn).toEqual({ display: 'block', align: 'start' });
});

it('a selection of cut text shows, the name and what trails it', async () => {
  const { page } = fixture;
  await page.evaluate((s) => (window as unknown as { show(s: Shown): void }).show(s), {
    name: 'HEM 201 A',
    trails: '3 chains, one ligand',
    width: (await width('HEM 201 A')) + 4 + (await width('3 chains…')),
    drawn: ['x'],
  } as Shown);
  await settled();
  const cut = page.locator('#cut [data-trails]');
  const before = await cut.screenshot();
  await page.evaluate(() => getSelection()!.selectAllChildren(document.querySelector('#cut [data-trails]')!));
  await settled();
  const after = await cut.screenshot();
  await page.evaluate(() => getSelection()!.removeAllRanges());
  expect(after.equals(before)).toBe(false);
});

describe('one of a list', () => {
  const tip = () =>
    fixture.page.evaluate(() => {
      const t = document.querySelector<HTMLElement>('[role="tooltip"]')!;
      const r = t.getBoundingClientRect();
      const over = [...document.querySelectorAll('#list [role="option"]')].filter((o) => {
        const b = o.getBoundingClientRect();
        return b.left < r.right && b.right > r.left && b.top < r.bottom && b.bottom > r.top;
      });
      return { text: t.hidden ? undefined : t.textContent, over: over.map((o) => (o as HTMLElement).dataset.n) };
    });

  it('its tip by the keyboard covers none of the list', async () => {
    const { page } = fixture;
    await page.evaluate(() => (window as unknown as { list(): void }).list());
    await settled();
    await page.keyboard.press('Tab');
    await settled();
    expect(await tip()).toEqual({ text: 'The chain of number one here', over: [] });
    await page.keyboard.press('Tab');
    await settled();
    expect(await tip()).toEqual({ text: 'The chain of number two here', over: [] });
  });

  it('its tip by a finger is over it, never under the finger or on the next', async () => {
    const { page } = fixture;
    await page.evaluate(() => (window as unknown as { list(): void }).list());
    await settled();
    await page.evaluate(() => {
      const el = document.querySelector('#list [data-n="two"] [data-words]')!;
      const r = el.getBoundingClientRect();
      el.dispatchEvent(
        new PointerEvent('pointerdown', {
          bubbles: true,
          isPrimary: true,
          pointerType: 'touch',
          clientX: r.left + 5,
          clientY: r.top + 5,
        }),
      );
    });
    await page.waitForFunction(() => !document.querySelector<HTMLElement>('[role="tooltip"]')!.hidden);
    await settled();
    const { text, over } = await tip();
    expect(text).toBe('The chain of number two here');
    expect(over).not.toContain('two');
    expect(over).not.toContain('three');
  });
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

// Last, each on a page of its own: they change its sheets.
describe('whatever is not there, the text shows', () => {
  const open = () =>
    openFixture('cut-text', 'components/cut-text/_test/cut-text.fixture.tsx', { width: 800, height: 200 });
  /** The browser's own cut in the expected boxes: what is drawn where the words are not. */
  const plain = async (page: FixturePage['page'], s: Shown) => {
    await page.evaluate((s) => {
      (window as unknown as { show(s: Shown): void }).show(s);
      for (const el of document.querySelectorAll<HTMLElement>('#expected > span'))
        el.style.cssText += `; overflow: hidden; text-overflow: ellipsis; flex: ${el.nextSibling ? '0 1 auto' : '1 1 0'}; min-width: 0; padding: 0; margin: 0`;
    }, s);
    await page.evaluate(() => new Promise((d) => requestAnimationFrame(() => requestAnimationFrame(d))));
    const cut = await page.locator('#cut').screenshot();
    expect(cut.equals(await page.locator('#expected').screenshot()), JSON.stringify(s)).toBe(true);
  };
  const cases = async (page: FixturePage['page']) => {
    const w = await width('Hemoglobin sub…');
    await plain(page, { name: Name, drawn: [Name], width: w });
    await plain(page, { name: Name, drawn: [Name], width: 400 });
    // what trails: whole, and cut
    const name = (await width('HEM 201 A')) + 4;
    const trails = '3 chains, one ligand';
    await plain(page, { name: 'HEM 201 A', trails, drawn: ['HEM 201 A', trails], width: name + (await width(trails)) });
    await plain(page, {
      name: 'HEM 201 A',
      trails,
      drawn: ['HEM 201 A', trails],
      width: name + (await width('3 chains, o…')),
    });
  };

  it.each([
    ['the alternative text of `content`', ' / ""', ' / none-such'],
    ['the hyphen’s character', 'hyphenate-character', 'no-such-character'],
  ])('%s', async (_, from, to) => {
    const other = await open();
    try {
      // (the sheets keep the last `content` alone: the plain one before it, as such a browser reads them)
      await other.page.evaluate(() =>
        (window as unknown as { lacking(a: string, b: string): number }).lacking(
          'attr(data-words) / ""',
          'attr(data-words)',
        ),
      );
      const found = await other.page.evaluate(
        ([from, to]) => (window as unknown as { lacking(a: string, b: string): number }).lacking(from, to),
        [from, to] as const,
      );
      expect(found).toBeGreaterThan(0);
      await cases(other.page);
    } finally {
      await other.close();
    }
  });

  it('every animation stopped by the page', async () => {
    const other = await open();
    try {
      await other.page.addStyleTag({ content: '*, *::before, *::after { animation: none !important }' });
      await cases(other.page);
    } finally {
      await other.close();
    }
  });

  it('scroll timelines: the same words', async () => {
    const other = await open();
    try {
      await other.page.evaluate(() =>
        (window as unknown as { lacking(a: string, b: string): number }).lacking(
          'animation-timeline: scroll(',
          'animation-timeline: no-scroll(',
        ),
      );
      for (const [name, drawn] of [
        [Name, Name],
        [Name, 'Hemoglobin subunit…'],
      ]) {
        const w = await width(drawn);
        await other.page.evaluate((s) => (window as unknown as { show(s: Shown): void }).show(s), {
          name,
          drawn: [drawn],
          width: w,
        } as Shown);
        await other.page.evaluate(() => new Promise((d) => requestAnimationFrame(() => requestAnimationFrame(d))));
        const cut = await other.page.locator('#cut').screenshot();
        expect(cut.equals(await other.page.locator('#expected').screenshot()), drawn).toBe(true);
      }
      await aligned(other.page, 'end');
    } finally {
      await other.close();
    }
  });
});
