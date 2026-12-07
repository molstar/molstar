/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A tree in Chromium (tree §1, styles §10, list §2, selection §1), by hand (`pnpm -C packages/ui test:browser`): a row's
// focus to the frame drawn at most a plain button's plus 4 ms (the medians of 20); a cut row's whole text on hover, an
// uncut one's none; a grouped list's head at the top while its group scrolls; Shift+↓ held through a virtual list keeps
// the focused row in view and ranges over the rows scrolled in. The page (`tree-focus.fixture.tsx`) is built with
// Vite's build API into `MOLSTAR_BROWSER_OUT` (else a temporary folder, removed after the run) and loaded from `file://`
// in an installed Chromium (`browserPath`). `tsconfig.browser.json` type-checks this tier (the package's excludes
// `_test`); `test:browser` runs it first.

import { existsSync, mkdirSync, mkdtempSync, readdirSync, rmSync, statSync, writeFileSync } from 'node:fs';
import { homedir, tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { type Browser, chromium, type Page } from 'playwright';
import { build } from 'vite';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';

const src = resolve(import.meta.dirname, '../../..');
/** A temporary folder of the run's own (removed after it), unless `MOLSTAR_BROWSER_OUT` names where to keep the page. */
const temporary = !process.env.MOLSTAR_BROWSER_OUT;
const out = process.env.MOLSTAR_BROWSER_OUT
  ? resolve(process.env.MOLSTAR_BROWSER_OUT, 'tree-focus')
  : mkdtempSync(join(tmpdir(), 'msui-tree-focus-'));

/**
 * An installed Chromium, never downloaded: `MOLSTAR_BROWSER`, else in Playwright's cache the newest headless shell, else
 * the newest full Chromium (run headless); none installed fails here, naming where it looked.
 */
function browserPath(): string {
  if (process.env.MOLSTAR_BROWSER) return process.env.MOLSTAR_BROWSER;
  const cache =
    process.env.PLAYWRIGHT_BROWSERS_PATH ??
    (process.platform === 'darwin'
      ? join(homedir(), 'Library/Caches/ms-playwright')
      : process.platform === 'win32'
        ? join(homedir(), 'AppData/Local/ms-playwright')
        : join(homedir(), '.cache/ms-playwright'));
  if (!existsSync(cache))
    throw new Error(`no Playwright Chromium installed (no ${cache}); set MOLSTAR_BROWSER to a Chromium's executable`);
  const names = [
    'chrome-headless-shell',
    'chrome-headless-shell.exe',
    'Google Chrome for Testing',
    'chrome',
    'chrome.exe',
  ];
  const find = (dir: string, depth: number): string | undefined => {
    for (const name of readdirSync(dir)) {
      const p = join(dir, name);
      if (names.includes(name) && statSync(p).isFile()) return p;
      if (depth > 0 && statSync(p).isDirectory()) {
        const hit = find(p, depth - 1);
        if (hit) return hit;
      }
    }
    return undefined;
  };
  const revision = (d: string) => Number(d.slice(d.lastIndexOf('-') + 1));
  for (const kind of ['chromium_headless_shell-', 'chromium-']) {
    const dirs = readdirSync(cache)
      .filter((d) => d.startsWith(kind) && existsSync(join(cache, d, 'INSTALLATION_COMPLETE')))
      .sort((a, b) => revision(b) - revision(a));
    for (const d of dirs) {
      const hit = find(join(cache, d), 5);
      if (hit) return hit;
    }
  }
  throw new Error(
    `no Playwright headless shell or Chromium installed in ${cache}; set MOLSTAR_BROWSER to a Chromium's executable`,
  );
}

let browser: Browser;
let page: Page;

beforeAll(async () => {
  mkdirSync(out, { recursive: true });
  await build({
    configFile: false,
    root: src,
    logLevel: 'warn',
    publicDir: false,
    resolve: {
      conditions: ['molstar-src', 'module', 'browser', 'development|production'],
      alias: [{ find: /^@molstar\/ui\/(.*)$/, replacement: `${src}/$1` }],
    },
    define: { 'process.env.NODE_ENV': '"production"' },
    build: {
      outDir: out,
      emptyOutDir: false,
      minify: false,
      lib: {
        entry: join(src, 'components/tree/_test/tree-focus.fixture.tsx'),
        formats: ['iife'],
        name: 'TreeFocusFixture',
        fileName: () => 'fixture.js',
        cssFileName: 'fixture',
      },
    },
  });
  // A classic script: a module from `file://` is refused (its origin is null).
  writeFileSync(
    join(out, 'index.html'),
    '<!doctype html><html><head><meta charset="utf-8"><title>Tree focus</title></head><body><script src="fixture.js"></script></body></html>',
  );
  browser = await chromium.launch({ headless: true, executablePath: browserPath() });
  page = await browser.newPage({ viewport: { width: 1200, height: 800 } });
  const errors: string[] = [];
  page.on('pageerror', (e) => errors.push(e.message));
  await page.goto(pathToFileURL(join(out, 'index.html')).href);
  const ready = await page.evaluate(() => window.fixture.ready());
  expect(errors).toEqual([]);
  expect(ready).toBe(true);
});

afterAll(async () => {
  await browser?.close();
  if (temporary) rmSync(out, { recursive: true, force: true });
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
