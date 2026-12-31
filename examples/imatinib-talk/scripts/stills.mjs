/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Makes app/stills/*.webp, what a slide shows until its picture is live, and on paper: the talk's own pictures, taken out
// of the talk itself in an installed Chrome. Again whenever a picture changes.
// node scripts/stills.mjs   (once `npx tsc -b cli/app` and `pnpm --filter molstar build` were run)

import { mkdtemp, readFile, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { pack } from '@molstar/app-cli';
import { chromium } from 'playwright';

const app = fileURLToPath(new URL('../app', import.meta.url));
const data = new URL('../../../data/examples/', import.meta.url);
/** From this repository, not from the network. */
const entries = (ids) =>
  Promise.all(
    ids.map(async (entry) => ({
      address: `https://www.ebi.ac.uk/pdbe/entry-files/download/${entry}.bcif`,
      bytes: new Uint8Array(await readFile(new URL(`${entry}.bcif`, data))),
      entry,
    })),
  );

const out = await mkdtemp(path.join(tmpdir(), 'imatinib-talk-'));
const browser = await chromium.launch({ channel: 'chrome' });
try {
  await pack({ app, out: path.join(out, 'site'), entries });
  const page = await browser.newPage({ viewport: { width: 1280, height: 720 } });
  await page.goto(pathToFileURL(path.join(out, 'site/index.html')).href);
  const slides = await page.$$eval('.slide[data-still]', (all) => all.map((s) => [s.dataset.still, s.id]));
  for (const [still, id] of new Map(slides)) {
    await page.evaluate((hash) => (location.hash = hash), id);
    await page.waitForSelector('[data-live="yes"]', { timeout: 60_000 });
    // (the camera is on its way)
    await page.waitForTimeout(1500);
    const { bytes, message } = await page.evaluate(async () => {
      const element = document.getElementById('picture');
      const { plugin } = element.molstar.app;
      const size = { width: 1.5 * element.clientWidth, height: 1.5 * element.clientHeight };
      const args = { size, transparent: true, format: 'webp', quality: 0.8 };
      const { ok, value, message } = await (await plugin).commands.run('export.image', args);
      return ok ? { bytes: [...new Uint8Array(await value.arrayBuffer())] } : { message };
    });
    if (!bytes) throw new Error(message);
    await writeFile(path.join(app, 'stills', `${still}.webp`), new Uint8Array(bytes));
    console.log(`${still}.webp: ${bytes.length} bytes`);
  }
} finally {
  await browser.close();
  await rm(out, { recursive: true, force: true });
}
