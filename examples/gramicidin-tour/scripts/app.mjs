/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the guide shows, a folder each in build/:
// - viewer: the viewer of viewer/, with the structure it reads beside it;
// - exported: the scene as a page, as it was unzipped;
// - app: that page with the files of app/ in place of its own, and Mol* itself in place of <mvs-story>
//   (`npx @molstar/app-cli runtime molstar`).
// node scripts/app.mjs   (once `npx tsc -b` was run)

import { cp, mkdir, readFile, rm, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { dataTable } from '@molstar/app-builder-extension';
import { molstarFiles, storyFiles } from '@molstar/app-cli';
import { archiveBuffer } from '@molstar/core/data/archive';
import { Task } from '@molstar/core/task';
import { unzip } from '@molstar/core/util/zip/zip';
import { exportScene } from './export.mjs';
import { structureFile } from './files.mjs';

async function write(folder, files) {
  for (const [name, bytes] of files) {
    await mkdir(path.dirname(path.join(folder, name)), { recursive: true });
    await writeFile(path.join(folder, name), bytes);
  }
}

const at = (file) => fileURLToPath(new URL(file, import.meta.url));

/** Writes them, new. `molstar` as for `exportScene`; what was exported, and the folders. */
export async function makeApp({ molstar } = {}) {
  const out = at('../build');
  const [viewer, exported, app] = ['viewer', 'exported', 'app'].map((name) => path.join(out, name));
  for (const folder of [viewer, exported, app]) await rm(folder, { recursive: true, force: true });

  const made = await exportScene({ molstar });
  const files = Object.entries(await Task.create('Unzip', (ctx) => unzip(ctx, archiveBuffer(made.file.bytes))).run());
  await write(exported, files);

  const isKept = ([name]) => !name.startsWith('mvs-story/') && name !== 'HOW-TO-CHANGE.md';
  await write(app, files.filter(isKept));
  await write(path.join(app, 'molstar'), (await molstarFiles('file', molstar, 'light')).files);
  await cp(at('../app'), app, { recursive: true });

  await cp(at('../viewer'), viewer, { recursive: true });
  const page = path.join(viewer, 'index.html');
  const table = '<script src="data/files.js"></script>';
  await writeFile(page, (await readFile(page, 'utf8')).replace(/(?=<script)/, `${table}\n    `));
  await write(path.join(viewer, 'data'), dataTable([await structureFile()], 'file').files);
  return { ...made, viewer, exported, app };
}

/** What the viewer needs beside it to export: Mol*'s files for a page (`AppExport.with({ runtime: 'page' })`). */
export async function writeRuntime(folder, { molstar } = {}) {
  await write(path.join(folder, 'molstar'), (await molstarFiles('file', molstar, 'light')).files);
  await write(path.join(folder, 'mvs-story'), (await storyFiles('file', molstar, 'light')).files);
}

if (import.meta.url === pathToFileURL(process.argv[1] ?? '').href) {
  const { viewer, exported, app } = await makeApp();
  console.log(`${viewer}\n${exported}\n${app}`);
}
