/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mkdir, readdir, readFile, rm } from 'node:fs/promises';
import path from 'node:path';
import { gzipSync } from 'node:zlib';
import type { Plugin } from 'vite';
import { buildViewFiles } from '../../scripts/view-distribution.mjs';
import { monorepoRoot } from '../packages.js';

// The guides' app (`examples/p53-variants`), packed by `molstar-app` as the Storybook runs or is built: the slides show
// the package itself, its sizes and what the command said. Made once, when a guide first asks for it.

const ModuleId = 'virtual:packed-app';
const ResolvedId = `\0${ModuleId}`;
/** Where its files are, beside the Storybook's page. */
const Base = 'packed-app';
const Cache = path.join(monorepoRoot, 'storybook/node_modules/.cache/packed-app');
const App = path.join(monorepoRoot, 'examples/p53-variants/app');
/** The structure from this repository: neither a build nor a guide needs the network. */
const Entry = path.join(monorepoRoot, 'data/examples/1tup.bcif');
const EntryAddress = 'https://www.ebi.ac.uk/pdbe/entry-files/download/1tup.bcif';

const Types: Record<string, string> = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript',
  '.css': 'text/css',
  '.json': 'application/json',
  '.zip': 'application/zip',
};

export interface PackedForm {
  /** The page, or the file to download; from the Storybook's page. */
  readonly address: string;
  /** Its size as a file, and what a visitor's browser takes; bytes. */
  readonly size: number;
  readonly gzipped: number;
}
export interface PackedModules extends PackedForm {
  /** What it loads before there is a picture. */
  readonly first: number;
}
export interface PackedApp {
  readonly folder: PackedForm;
  readonly zip: PackedForm;
  readonly page: PackedForm;
  readonly modules: PackedModules;
  /** The command's own words. */
  readonly packed: string;
  /** Of the package, and of the app before it was packed; none where no browser is installed. */
  readonly checked?: string;
  readonly uncheckable?: string;
}

async function make(): Promise<PackedApp> {
  const { check, checkWords, pack, packWords } = await import('@molstar/app-cli').catch((e) => {
    throw new Error(`The guides' app is packed by the built @molstar/app-cli: run \`npx tsc -b cli/app\` first. ${e}`);
  });
  const molstar = path.join(Cache, 'molstar');
  await rm(Cache, { recursive: true, force: true });
  await mkdir(Cache, { recursive: true });
  const { start } = await buildViewFiles({ root: monorepoRoot, outDir: molstar });
  const entries = async () => [{ address: EntryAddress, bytes: new Uint8Array(await readFile(Entry)), entry: '1tup' }];
  const at = (name: string) => path.join(Cache, 'files', name);
  const run = (out: string, layout: 'file' | 'modules' = 'file') =>
    pack({ app: App, out: at(out), layout, molstar, entries });
  const reports = await Promise.all([
    run('site'),
    run('p53-variants.zip'),
    run('p53-variants.html'),
    run('modules', 'modules'),
  ]);
  const [folder, zip, page, modules] = reports.map((r, i) => {
    const name = path.basename(r.out);
    const { size } = r;
    return { address: `${Base}/${name}${i % 3 ? '' : '/index.html'}`, size, gzipped: r.gzipped };
  });
  const said = (text: string) =>
    text.replaceAll(at('site'), 'p53-site').replaceAll(at('p53-variants.zip'), 'p53-variants.zip');
  // all but Mol*'s chunks that wait to be asked for
  let first = 0;
  const site = at('modules');
  for (const entry of await readdir(site, { recursive: true, withFileTypes: true })) {
    const file = path.join(entry.parentPath, entry.name);
    const name = path.relative(site, file).split(path.sep).join('/');
    const isLate = name.startsWith('molstar/') && !start.files.includes(name.slice('molstar/'.length));
    if (entry.isFile() && !isLate && !name.startsWith('source/') && !name.endsWith('.txt'))
      first += gzipSync(await readFile(file)).length;
  }
  const checked = await check({ page: at('site') }).then(
    (r) => ({ checked: said(checkWords(r)) }),
    (e: Error) => ({ uncheckable: e.message }),
  );
  return { folder, zip, page, modules: { ...modules, first }, packed: said(packWords(reports[1])), ...checked };
}

export function packedAppPlugin(): Plugin {
  let made: Promise<PackedApp> | undefined;
  const once = () => {
    made ??= make();
    // (asked again after what failed is mended)
    made.catch(() => (made = undefined));
    return made;
  };
  let isBuild = false;
  return {
    name: 'molstar-packed-app',
    configResolved: (config) => void (isBuild = config.command === 'build'),
    resolveId: (id) => (id === ModuleId ? ResolvedId : null),
    async load(id) {
      if (id !== ResolvedId) return null;
      return `export default ${JSON.stringify(await once())};`;
    },
    configureServer(server) {
      server.middlewares.use(`/${Base}`, async (req, res, next) => {
        const file = path.join(Cache, 'files', decodeURIComponent(new URL(req.url!, 'http://x').pathname));
        if (!file.startsWith(path.join(Cache, 'files'))) return next();
        try {
          const bytes = await readFile(file);
          res.setHeader('Content-Type', Types[path.extname(file)] ?? 'application/octet-stream');
          res.end(bytes);
        } catch {
          next();
        }
      });
    },
    async generateBundle() {
      if (!isBuild || !made) return;
      await made;
      const root = path.join(Cache, 'files');
      for (const entry of await readdir(root, { recursive: true, withFileTypes: true })) {
        if (!entry.isFile()) continue;
        const file = path.join(entry.parentPath, entry.name);
        const fileName = `${Base}/${path.relative(root, file).split(path.sep).join('/')}`;
        this.emitFile({ type: 'asset', fileName, source: await readFile(file) });
      }
    },
  };
}
