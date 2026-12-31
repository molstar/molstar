/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The same page three times, its picture drawn at once instead of behind the still: by the ready-made file, by the parts,
// by a canvas; and by the canvas as it first was, before its look was said. For the guide, which packs each and says what it takes to load.
// node scripts/ways.mjs: build/ways/<way>

import { cp, readFile, rm, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

export const Ways = ['ready-made', 'parts', 'canvas', 'canvas-first'];

const at = (file) => fileURLToPath(new URL(file, import.meta.url));
const Look = /\/\/ #region canvas-look[\s\S]*?\/\/ #endregion/;
const Still = /\s*<button type="button" id="still">[\s\S]*?<\/button>/;

/** The folders, by way; in the package, whose Mol* they import. */
export async function makeWays() {
  const out = at('../build/ways');
  await rm(out, { recursive: true, force: true });
  const folders = {};
  for (const way of Ways) {
    const folder = (folders[way] = path.join(out, way));
    await cp(at('../app'), folder, { recursive: true, filter: (file) => !file.endsWith('still.webp') });
    const page = path.join(folder, 'index.html');
    const html = await readFile(page, 'utf8');
    await writeFile(page, html.replace(Still, '').replace('src="page.js"', `src="${way}.js"`));
    if (way !== 'canvas-first') continue;
    const code = await readFile(path.join(folder, 'canvas.js'), 'utf8');
    const first = code.replace(Look, 'const run = (id, args) => canvas.plugin.commands.run(id, args);');
    await writeFile(path.join(folder, `${way}.js`), first);
  }
  return folders;
}

if (import.meta.url === pathToFileURL(process.argv[1] ?? '').href)
  console.log(Object.values(await makeWays()).join('\n'));
