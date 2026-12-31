/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scene as a web page: what Export › Web page makes in the viewer, by the same command (`export.app`), with no
// browser. The guide's app begins with it.
// node scripts/export.mjs [out.zip]

import { readFile, writeFile } from 'node:fs/promises';
import { pathToFileURL } from 'node:url';
import { AppExport } from '@molstar/app-builder-extension/struct-plugin';
import { molstarFiles, storyFiles } from '@molstar/app-cli';
import { createStructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { PackedAssets } from '@molstar/struct-plugin/packed-files';
import { structureFile } from './files.mjs';

/** Stands for where the viewer has Mol*'s files for a page. */
const Runtime = 'https://viewer.example.org/page';

/** `molstar`: a folder `build/view` of the package, instead of the command's own. */
export async function exportScene({ molstar, format = 'zip' } = {}) {
  const files = {};
  const add = (address, bytes) => (files[address] = { file: URL.createObjectURL(new Blob([bytes])) });
  const { address, bytes } = await structureFile();
  add(address, bytes);
  for (const [name, b] of (await molstarFiles('file', molstar, 'light')).files) add(`${Runtime}/molstar/${name}`, b);
  for (const [name, b] of (await storyFiles('file', molstar, 'light')).files) add(`${Runtime}/mvs-story/${name}`, b);
  const plugin = await createStructPlugin(
    {
      ...DefaultStructPluginSpec(),
      extensions: [AppExport.with({ runtime: Runtime })],
      config: { security: { host: 'app' } },
    },
    { assets: () => ({ manager: new PackedAssets(files), disposeWithPlugin: true }) },
  );
  const run = async (id, args) => {
    const r = await plugin.commands.run(id, args, { origin: 'host' });
    if (!r.ok) throw new Error(`${id}: ${r.message}`);
    return r.value;
  };
  try {
    const session = await readFile(new URL('../viewer/scene.molsx', import.meta.url));
    await run('session.open', { data: new Uint8Array(session), confirm: true });
    const told = plugin.models.snapshots.steps.value.map(({ title, description }) => ({ title, description }));
    return { ...(await run('export.app', { format })), told };
  } finally {
    await plugin.dispose();
    for (const { file } of Object.values(files)) URL.revokeObjectURL(file);
  }
}

if (import.meta.url === pathToFileURL(process.argv[1] ?? '').href) {
  const { file, items, gaps } = await exportScene();
  const out = process.argv[2] ?? file.name;
  await writeFile(out, file.bytes);
  console.log(`${out}: ${file.bytes.length} bytes`);
  for (const { name, size } of items) console.log(`  ${name}: ${size}`);
  for (const { what, why } of gaps) console.log(`  not in it: ${what}, ${why}`);
}
