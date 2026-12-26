/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `<mvs-story>`'s text on its ground, as Chrome computes them, in the package's own build: both themes on a light and a
// dark page (jsdom resolves no variable). Here, since a browser is the root's dependency, not the package's.

// @module-tag heavy

import { spawnSync } from 'node:child_process';
import { existsSync, readFileSync } from 'node:fs';
import { createServer } from 'node:http';
import path from 'node:path';
import { chromium } from 'playwright';
import { afterAll, beforeAll, expect, it } from 'vitest';

const repo = path.resolve(import.meta.dirname, '../../..');
const build = path.join(repo, 'packages/struct/mvs/stories/build');
const Story = {
  metadata: { version: '1', timestamp: '2026-01-01T00:00:00Z', title: 'Ground' },
  kind: 'multiple',
  snapshots: [{ root: { kind: 'root' }, metadata: { key: 'a', title: 'A', description: 'Words to read.' } }],
};
const Page = `<!doctype html><script type="module" src="/mvs-story.js"></script>
<body><mvs-story style="display: block; height: 480px"></mvs-story>`;

let server;
let browser;
beforeAll(async () => {
  if (!existsSync(path.join(build, 'mvs-story.js'))) {
    const made = spawnSync(process.execPath, ['scripts/esbuild/app.mjs', 'packages/struct/mvs/stories', '--prd'], {
      cwd: repo,
      encoding: 'utf8',
    });
    expect(made.status, made.stderr).toBe(0);
  }
  server = createServer((request, response) => {
    const file = path.join(build, path.normalize(request.url));
    const isPage = request.url === '/';
    if (!isPage && !existsSync(file)) return response.writeHead(404).end();
    response.writeHead(200, { 'content-type': isPage ? 'text/html' : 'text/javascript' });
    response.end(isPage ? Page : readFileSync(file));
  });
  await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));
  browser = await chromium.launch().catch(() => chromium.launch({ channel: 'chrome' }));
}, 120_000);
afterAll(async () => {
  await browser?.close();
  server?.close();
});

it.each([
  ['light', '#ffffff', '#222222'],
  ['dark', '#14202b', '#e8e2d4'],
])('is read in both themes on a %s page', { timeout: 120_000 }, async (_, ground, ink) => {
  const page = await browser.newPage();
  await page.goto(`http://127.0.0.1:${server.address().port}/`);
  for (const theme of [undefined, 'light', 'dark']) {
    const { ratio, colors } = await page.evaluate(
      async ({ theme, ground, ink, story }) => {
        document.body.style.cssText = `background: ${ground}; color: ${ink}`;
        const el = document.querySelector('mvs-story');
        if (theme) el.setAttribute('theme', theme);
        if (!el.story) el.story = story;
        const find = (selector) => el.shadowRoot.querySelector(selector);
        while (!find('.stories-body')?.textContent.includes('Words to read.'))
          await new Promise((r) => setTimeout(r, 50));
        await new Promise((r) => setTimeout(r, 300));
        const pen = new OffscreenCanvas(1, 1).getContext('2d', { willReadFrequently: true });
        // painted one on another: whatever way the browser writes a color
        const painted = (...all) => {
          for (const c of all) {
            pen.fillStyle = c;
            pen.fillRect(0, 0, 1, 1);
          }
          return [...pen.getImageData(0, 0, 1, 1).data].slice(0, 3);
        };
        const under = [ground, getComputedStyle(find('.stories-page')).backgroundColor];
        const colors = [painted(...under), painted(...under, getComputedStyle(find('.stories-body')).color)];
        const light = colors.map((c) => {
          const [r, g, b] = c.map((v) => (v / 255 <= 0.04045 ? v / 255 / 12.92 : ((v / 255 + 0.055) / 1.055) ** 2.4));
          return 0.2126 * r + 0.7152 * g + 0.0722 * b;
        });
        return { ratio: (Math.max(...light) + 0.05) / (Math.min(...light) + 0.05), colors };
      },
      { theme, ground, ink, story: Story },
    );
    expect(ratio, `${theme ?? 'no theme'}: ${JSON.stringify(colors)}`).toBeGreaterThan(7);
  }
  await page.close();
});
