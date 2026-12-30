/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs/promises';
import http from 'node:http';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { chromium } from 'playwright';
import { Backends, buildViewFiles, FirstPicture } from './view-distribution.mjs';

// Records which late modules of `molstar-view.js` a first picture loads (a cartoon and sticks, as parts), in the installed
// Chrome: `node scripts/first-picture.mjs`. By hand, when the build says that one is gone, or a picture loads others.

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const outDir = await fs.mkdtemp(path.join(tmpdir(), 'molstar-first-picture-'));
const Page = `<!DOCTYPE html><div id="view" style="width:600px;height:400px"></div><script type="module">
import { mount, show, structure } from './molstar-view.js';
const view = mount('view', structure({ url: './1cbs.bcif', format: 'bcif' }, show('cartoon', 'polymer'), show('sticks', 'ligand')));
window.shown = view.ready.then((r) => JSON.stringify(r.issues));
</script>`;

// (a list with nothing in it always builds)
await fs.writeFile(path.join(root, FirstPicture), '[]\n');
const { start } = await buildViewFiles({ root, outDir });
const asked = new Set();
const server = http.createServer(async (request, response) => {
  const name = request.url.slice(1);
  asked.add(name);
  const at = name === '1cbs.bcif' ? path.join(root, 'data/examples/1cbs_full.bcif') : path.join(outDir, name);
  const body = name ? await fs.readFile(at).catch(() => undefined) : Page;
  const type = !name ? 'text/html' : name.endsWith('.js') ? 'text/javascript' : 'application/octet-stream';
  response.writeHead(body ? 200 : 404, { 'content-type': type }).end(body);
});
await new Promise((done) => server.listen(0, '127.0.0.1', done));
const browser = await chromium.launch({ channel: 'chrome' });
try {
  const page = await browser.newPage();
  await page.goto(`http://127.0.0.1:${server.address().port}/`);
  const issues = await page.evaluate(() => window.shown);
  if (issues !== '[]') throw new Error(`The picture has issues: ${issues}`);
} finally {
  await browser.close();
  server.close();
}
// (one with no facade is asked for by its last module, which the others are there for)
const isLate = new Set([...start.chunks.values()].flatMap((c) => c.dynamicImports));
const late = [...asked]
  .filter((name) => isLate.has(name) && !start.files.includes(name))
  .map((name) => start.chunks.get(name))
  .map((c) =>
    path
      .relative(root, c.facadeModuleId ?? c.moduleIds.at(-1))
      .split(path.sep)
      .join('/'),
  )
  // the backend is the browser's: named apart (`first-picture-backends.json`)
  .filter((module) => !Object.values(Backends).includes(module))
  .sort();
await fs.writeFile(path.join(root, FirstPicture), `${JSON.stringify(late, null, 2)}\n`);
await fs.rm(outDir, { recursive: true });
const told = start.filesOf([...late, ...Object.values(Backends)].map((id) => path.join(root, id))).files;
const missed = [...asked].filter((n) => n.startsWith('chunks/') && !told.includes(n));
console.log(
  `${FirstPicture}: ${late.length} modules, ${[...asked].length} files asked for${missed.length ? `; not told by them: ${missed.join(', ')}` : ''}`,
);
