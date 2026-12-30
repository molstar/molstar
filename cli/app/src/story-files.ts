/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files of `<mvs-story>` (`@molstar/mvs-stories`), copied as they are: it has a Mol* of its own in it.

import { createRequire } from 'node:module';
import { dirname, join, resolve } from 'node:path';
import type { DataLayout, MolstarSize } from '@molstar/app-builder-extension';
import { type Files, filesUnder, readIf } from './disk.js';
import { ExitCode, Failure } from './failure.js';

/** By layout: the module with its chunks, or one plain script. */
export const StoryFile = {
  file: { full: 'mvs-story.global.js', light: 'mvs-story.light.global.js' },
  modules: 'mvs-story.js',
} as const;
/** Its folder in a package. */
export const StoryFolder = 'mvs-story';

export interface StoryFiles {
  readonly version?: string;
  readonly size: MolstarSize;
  readonly files: Files;
}

/** `from`: a folder that may have them (as one with `molstar`'s files may); else the package's own. */
export async function storyFiles(layout: DataLayout, from?: string, asked: MolstarSize = 'full'): Promise<StoryFiles> {
  const root = dirname(createRequire(import.meta.url).resolve('@molstar/mvs-stories/package.json'));
  const full = layout === 'file' ? StoryFile.file.full : StoryFile.modules;
  const given = from && (await readIf(join(resolve(from), full))) ? resolve(from) : undefined;
  const folder = given ?? join(root, 'build');
  const light = layout === 'file' && asked === 'light' ? await readIf(join(folder, StoryFile.file.light)) : undefined;
  const name = light ? StoryFile.file.light : full;
  const script = light ?? (await readIf(join(folder, full)));
  if (!script) throw new Failure(`${folder} has no ${name}`, ExitCode.Io, ['Install `@molstar/mvs-stories` again.']);
  const files: Files = new Map([[name, script]]);
  if (layout === 'modules')
    for (const [chunk, bytes] of await filesUnder(join(folder, 'chunks')).catch(() => new Map() as Files))
      if (chunk.endsWith('.js')) files.set(`chunks/${chunk}`, bytes);
  for (const [licence, at] of [
    ['LICENSE', join(folder, '..', 'LICENSE')],
    ['THIRD-PARTY-LICENSES.txt', join(folder, 'THIRD-PARTY-LICENSES.txt')],
  ]) {
    const bytes = await readIf(at);
    if (bytes) files.set(licence, bytes);
  }
  const { version } = given ? {} : JSON.parse(new TextDecoder().decode(await readIf(join(root, 'package.json'))));
  return { files, size: light ? 'light' : 'full', ...(version ? { version } : {}) };
}

/** The address, or the npm name, of the script that brings `<mvs-story>`: its version where it says one. */
export function storyAddress(address: string): { version?: string } | undefined {
  // (beside the page, where the step `runtime` put it)
  if (/^(?![a-z]+:|\/\/)(?:.*\/)?mvs-story(?:(?:\.light)?\.global)?\.js$/.test(address)) return {};
  const m =
    /(?:^|\/)@molstar\/mvs-stories(?:@([\w.^~-]+))?(?:\/build\/(?:mvs-story(?:(?:\.light)?\.global)?|any-address)\.js)?(?:[?#].*)?$/.exec(
      address,
    );
  return m ? (m[1] ? { version: m[1] } : {}) : undefined;
}
