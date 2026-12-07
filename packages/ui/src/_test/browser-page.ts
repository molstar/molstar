/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The browser tier's page (`test:browser`, by hand): a fixture built with Vite's build API into `MOLSTAR_BROWSER_OUT`
// (else a temporary folder, removed after the run) and loaded from `file://` in an installed Chromium (`browserPath`,
// never downloaded). Shared by the `*.browser.ts` cases.

import { existsSync, mkdirSync, mkdtempSync, readdirSync, rmSync, statSync, writeFileSync } from 'node:fs';
import { homedir, tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { type Browser, chromium, type Page } from 'playwright';
import { build } from 'vite';

const src = resolve(import.meta.dirname, '..');

/**
 * An installed Chromium, never downloaded: `MOLSTAR_BROWSER`, else in Playwright's cache the newest headless shell, else
 * the newest full Chromium (run headless); none installed fails here, naming where it looked.
 */
export function browserPath(): string {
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

/** A fixture's page in Chromium: the page, the errors it threw, and the end (the browser closed, a temporary folder gone). */
export interface FixturePage {
  readonly page: Page;
  readonly errors: readonly string[];
  /** The folder the page was built into. */
  readonly out: string;
  close(): Promise<void>;
}

/**
 * Builds the fixture `entry` (a path under `src/`) as a classic script (a module from `file://` is refused: its origin
 * is null) into a folder named `name`, and opens it in a page of `viewport`'s size.
 */
export async function openFixture(
  name: string,
  entry: string,
  viewport = { width: 1200, height: 800 },
): Promise<FixturePage> {
  const temporary = !process.env.MOLSTAR_BROWSER_OUT;
  const out = process.env.MOLSTAR_BROWSER_OUT
    ? resolve(process.env.MOLSTAR_BROWSER_OUT, name)
    : mkdtempSync(join(tmpdir(), `msui-${name}-`));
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
        entry: join(src, entry),
        formats: ['iife'],
        name: 'Fixture',
        fileName: () => 'fixture.js',
        cssFileName: 'fixture',
      },
    },
  });
  writeFileSync(
    join(out, 'index.html'),
    `<!doctype html><html><head><meta charset="utf-8"><title>${name}</title></head><body><script src="fixture.js"></script></body></html>`,
  );
  const browser: Browser = await chromium.launch({ headless: true, executablePath: browserPath() });
  const page = await browser.newPage({ viewport });
  const errors: string[] = [];
  page.on('pageerror', (e) => errors.push(e.message));
  await page.goto(pathToFileURL(join(out, 'index.html')).href);
  return {
    page,
    errors,
    out,
    close: async () => {
      await browser.close();
      if (temporary) rmSync(out, { recursive: true, force: true });
    },
  };
}
