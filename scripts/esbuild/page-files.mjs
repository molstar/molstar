/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { collectLicences, formatLicences, LicencesFile } from './licences.mjs';
import { lightName, lightOptions } from './light.mjs';

/**
 * Mol*'s files that a page exported from the Struct* viewer draws with (`export.app`), by their folder in the viewer's
 * `page/`: where a build has them, and what the dev server makes them from. Beside each, its light one (`light.mjs`).
 */
export const PageFiles = {
  molstar: {
    script: 'molstar-view.global.js',
    build: 'distributions/molstar/build/view',
    entry: 'distributions/molstar/src/global.ts',
  },
  'mvs-story': {
    script: 'mvs-story.global.js',
    build: 'packages/struct/mvs/stories/build',
    entry: 'packages/struct/mvs/stories/src/index.ts',
  },
};

const Asked = /^\/apps\/struct-viewer\/build\/page\/([\w-]+)\/([\w.-]+)$/;

/**
 * The dev server's: a page's file built from the sources as they are when it is asked for, so an exported page is of the
 * code that is run, not of the last build. Undefined for another address.
 */
export function pageFileServer(root) {
  const { version } = JSON.parse(fs.readFileSync(path.join(root, 'version.json'), 'utf8'));
  const last = new Map();
  const make = async (folder, isLight) => {
    const { entry, script } = PageFiles[folder];
    // (Vite and the rest, only once a page is made)
    const { buildViewScript } = await import('../view-distribution.mjs');
    const made = await buildViewScript(root, path.join(root, entry), version, path.join(root, script), {
      write: false,
      metafile: true,
      ...(isLight ? lightOptions(root, script) : {}),
    });
    last.set(folder, made);
    return made;
  };
  return async (pathname) => {
    const [, folder, name] = Asked.exec(pathname) ?? [];
    if (!folder || !Object.hasOwn(PageFiles, folder)) return undefined;
    const { script } = PageFiles[folder];
    const isLight = name === lightName(script);
    if (isLight || name === script) return Buffer.from((await make(folder, isLight)).outputFiles[0].contents);
    if (name !== LicencesFile) return undefined;
    // of the script asked for just before it
    const { metafile } = last.get(folder) ?? (await make(folder));
    return Buffer.from(formatLicences(script, collectLicences(root, Object.keys(metafile.inputs))));
  };
}
