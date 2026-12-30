/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Makes app/still.webp, what a reader sees before Mol* is there: the page's own picture, taken out of the page itself in
// an installed Chrome. Twice its size on the page, with nothing behind it, so that it stands in light and in dark.
// node scripts/still.mjs   (once `npx tsc -b cli/app` and `pnpm --filter molstar build` were run)

import { mkdtemp, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { pack } from '@molstar/app-cli';
import { chromium } from 'playwright';

const app = fileURLToPath(new URL('../app', import.meta.url));
const out = await mkdtemp(path.join(tmpdir(), 'double-helix-'));
const browser = await chromium.launch({ channel: 'chrome' });
try {
  await pack({ app, out: path.join(out, 'site') });
  const page = await browser.newPage({ viewport: { width: 1200, height: 900 } });
  await page.goto(pathToFileURL(path.join(out, 'site/index.html')).href);
  await page.click('#still');
  await page.waitForSelector('#still', { state: 'detached' });
  const { bytes, message } = await page.evaluate(async () => {
    const element = document.getElementById('picture');
    const { plugin } = element.molstar.app;
    const { clientWidth, clientHeight } = element;
    const size = { width: 2 * clientWidth, height: 2 * clientHeight };
    const { ok, value, message } = await (await plugin).commands.run('export.image', {
      size,
      transparent: true,
      format: 'webp',
      quality: 0.8,
    });
    return ok ? { bytes: [...new Uint8Array(await value.arrayBuffer())] } : { message };
  });
  if (!bytes) throw new Error(message);
  await writeFile(path.join(app, 'still.webp'), new Uint8Array(bytes));
  console.log(`still.webp: ${bytes.length} bytes`);
} finally {
  await browser.close();
  await rm(out, { recursive: true, force: true });
}
