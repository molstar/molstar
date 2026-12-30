/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `new`: readable source to go on from, of its own (a sample) or around a scene that somebody has. `pack` of a scene
// alone is that, packed.

import { mkdtemp, readdir, rm } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { basename, dirname, join, resolve } from 'node:path';
import { type StoryPage, templateFiles, type TemplateName } from '@molstar/app-builder-extension';
import { isDocument, namedByDocument, readDocument } from './documents.js';
import { type Files, isFolder, isIn, readIf, writeInto } from './disk.js';
import { ExitCode, Failure } from './failure.js';

/** Mol*'s own scenes and sessions, which no page opens yet. */
const isSession = (path: string) => /\.mol(?:s?[jx])$/i.test(path);
export const isScene = (path: string) => isDocument(path) || isSession(path);

async function version(): Promise<string> {
  const manifest = await readIf(join(import.meta.dirname, '../package.json'));
  return (JSON.parse(new TextDecoder().decode(manifest)) as { version: string }).version;
}

/** The files of a new app; `scene`: a MolViewSpec document, with the files it has beside it. */
export async function newApp(template: TemplateName, scene?: string): Promise<Files> {
  const files: Files = new Map();
  let story: StoryPage | undefined;
  if (scene !== undefined) {
    const path = resolve(scene);
    const bytes = await readIf(path);
    if (!bytes) throw new Failure(`${scene} is not there`, ExitCode.Usage);
    if (isSession(path))
      throw new Failure(`${scene} is a session of the viewer, which no page opens yet`, ExitCode.Usage, [
        'Save the scene as MolViewSpec (.mvsj or .mvsx) and give that.',
      ]);
    if (!isDocument(path)) throw new Failure(`${scene} is no MolViewSpec document (.mvsj, .mvsx)`, ExitCode.Usage);
    const name = basename(path);
    const file = { address: `./${encodeURIComponent(name)}`, bytes };
    const document = await readDocument(file);
    const title = document.data.metadata?.title?.trim() || name.replace(/\.\w+$/, '');
    story = { title, scene: encodeURIComponent(name) };
    files.set(name, bytes);
    const folder = dirname(path);
    for (const { address } of namedByDocument(file, document)) {
      if (!address.startsWith('./')) continue;
      const own = join(folder, address);
      // (one that is not there is told as it is packed)
      const there = isIn(folder, own) ? await readIf(own) : undefined;
      if (there) files.set(address.slice(2), there);
    }
  }
  const made = templateFiles(template, { version: await version(), ...(story ? { story } : {}) });
  for (const [name, text] of Object.entries(made)) {
    if (files.has(name)) throw new Failure(`The scene has a file ${name} of its own: rename it`, ExitCode.Usage);
    files.set(name, new TextEncoder().encode(text));
  }
  return files;
}

/** The step `new`: into a folder that is new or empty. */
export async function newStep(folder: string, template: TemplateName, scene?: string): Promise<Files> {
  const at = resolve(folder);
  if (((await isFolder(at)) && (await readdir(at)).length) || (await readIf(at)))
    throw new Failure(`${folder} is there already: nothing is written`, ExitCode.Usage, ['Name a new folder.']);
  const files = await newApp(template, scene);
  await writeInto(at, files);
  return files;
}

/** Runs `work` with the page of a scene, in a folder that goes after it. */
export async function withScenePage<T>(scene: string, work: (folder: string) => Promise<T>): Promise<T> {
  const files = await newApp('story', scene);
  const folder = await mkdtemp(join(tmpdir(), 'molstar-app-scene-'));
  try {
    await writeInto(folder, files);
    return await work(folder);
  } finally {
    await rm(folder, { recursive: true, force: true });
  }
}
