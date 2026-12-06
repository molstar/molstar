/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A tree in Chromium (tree §1, styles §10, list §2), by hand (`pnpm -C packages/ui test:browser`): a row's focus to the
// frame drawn at most a plain button's plus 4 ms (the medians of 20); a cut row's whole text on hover, an uncut one's
// none; a grouped list's head at the top while its group scrolls. The page (`tree-focus.fixture.tsx`) is built with
// Vite's build API into `MOLSTAR_BROWSER_OUT` (else a temporary folder) and loaded from `file://` in Playwright's
// installed Chromium: the revision this Playwright asks for, else the newest one installed, else `MOLSTAR_BROWSER`.

import { existsSync, mkdirSync, mkdtempSync, readdirSync, statSync, writeFileSync } from 'node:fs';
import { homedir, tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { type Browser, chromium, type Page } from 'playwright';
import { build } from 'vite';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';

const src = resolve(import.meta.dirname, '../../..');
const out = process.env.MOLSTAR_BROWSER_OUT
  ? resolve(process.env.MOLSTAR_BROWSER_OUT, 'tree-focus')
  : mkdtempSync(join(tmpdir(), 'msui-tree-focus-'));

/** An installed Chromium: the env's, this Playwright's own revision, else the newest in its cache. Never downloaded. */
function browserPath(): string | undefined {
  if (process.env.MOLSTAR_BROWSER) return process.env.MOLSTAR_BROWSER;
  const own = chromium.executablePath();
  if (existsSync(own)) return undefined;
  const cache =
    process.env.PLAYWRIGHT_BROWSERS_PATH ??
    (process.platform === 'darwin'
      ? join(homedir(), 'Library/Caches/ms-playwright')
      : process.platform === 'win32'
        ? join(homedir(), 'AppData/Local/ms-playwright')
        : join(homedir(), '.cache/ms-playwright'));
  if (!existsSync(cache)) throw new Error(`no Playwright Chromium installed (${cache})`);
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
  throw new Error(`no Playwright Chromium installed in ${cache}`);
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
