/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mkdir, readdir, readFile, rm, writeFile } from 'node:fs/promises';
import path from 'node:path';
import type { Plugin } from 'vite';
import { buildViewFiles } from '../../scripts/view-distribution.mjs';
import { monorepoRoot } from '../packages.js';

// The guides' apps, packed by `molstar-app` as the Storybook runs or is built: the slides show the package itself, its
// sizes and what the command said. Each is made once, when a guide first asks for it (`virtual:packed-app/<example>`).

const ModuleId = 'virtual:packed-app/';
const ResolvedId = `\0${ModuleId}`;
/** Where its files are, beside the Storybook's page. */
const Base = 'packed-app';
const Cache = path.join(monorepoRoot, 'storybook/node_modules/.cache/packed-app');
const Files = path.join(Cache, 'files');
/** Of `examples/`; and the templates as `molstar-app new` writes them, with the entry each reads. */
const Apps: readonly string[] = ['p53-variants', 'hemoglobin-exhibit'];
const Templates: Readonly<Record<string, { readonly template: 'app' | 'story'; readonly entry: string }>> = {
  'lysozyme-places': { template: 'app', entry: '1hew' },
  'streptavidin-story': { template: 'story', entry: '1stp' },
};
/** From this repository: neither a build nor a guide needs the network. */
const readEntries = (ids: readonly string[]) =>
  Promise.all(
    ids.map(async (entry) => ({
      address: `https://www.ebi.ac.uk/pdbe/entry-files/download/${entry}.bcif`,
      bytes: new Uint8Array(await readFile(path.join(monorepoRoot, `data/examples/${entry}.bcif`))),
      entry,
    })),
  );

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
export interface PackedApp {
  readonly folder: PackedForm;
  readonly zip: PackedForm;
  readonly page: PackedForm;
  readonly modules: PackedForm;
  /** The command's own words. */
  readonly packed: string;
  /** Of the package, and of the app before it was packed; none where no browser is installed. */
  readonly checked?: string;
  readonly uncheckable?: string;
}

/** Mol* as it is packed, of this repository's build; one for all the apps. */
let molstarFiles: Promise<string> | undefined;
async function buildMolstar(): Promise<string> {
  const molstar = path.join(Cache, 'molstar');
  await rm(Cache, { recursive: true, force: true });
  await mkdir(Cache, { recursive: true });
  await buildViewFiles({ root: monorepoRoot, outDir: molstar });
  return molstar;
}

async function make(name: string): Promise<PackedApp> {
  const { check, checkWords, newApp, pack, packWords } = await import('@molstar/app-cli').catch((e) => {
    throw new Error(
      `The guides' apps are packed by the built @molstar/app-cli: run \`npx tsc -b cli/app\` first. ${e}`,
    );
  });
  molstarFiles ??= buildMolstar();
  molstarFiles.catch(() => (molstarFiles = undefined));
  const molstar = await molstarFiles;
  const from = Templates[name];
  const app = from ? path.join(Cache, 'new', name) : path.join(monorepoRoot, 'examples', name, 'app');
  if (from) {
    await mkdir(app, { recursive: true });
    for (const [file, bytes] of await newApp(from.template)) await writeFile(path.join(app, file), bytes);
  }
  const at = (file: string) => path.join(Files, name, file);
  const run = (out: string, layout: 'file' | 'modules' = 'file') =>
    pack({ app, out: at(out), layout, molstar, entries: readEntries, ...(from ? { data: [from.entry] } : {}) });
  const reports = await Promise.all([run('site'), run(`${name}.zip`), run(`${name}.html`), run('modules', 'modules')]);
  const [folder, zip, page, modules] = reports.map((r, i) => {
    const file = path.basename(r.out);
    return { address: `${Base}/${name}/${file}${i % 3 ? '' : '/index.html'}`, size: r.size, gzipped: r.gzipped };
  });
  const said = (text: string) => text.replaceAll(at('site'), name).replaceAll(at(`${name}.zip`), `${name}.zip`);
  const checked = await check({ page: at('site') }).then(
    (r) => ({ checked: said(checkWords(r)) }),
    (e: Error) => ({ uncheckable: e.message }),
  );
  return { folder, zip, page, modules, packed: said(packWords(reports[1])), ...checked };
}

export function packedAppPlugin(): Plugin {
  const made = new Map<string, Promise<PackedApp>>();
  const once = (name: string) => {
    let app = made.get(name);
    if (!app) {
      app = make(name);
      made.set(name, app);
      // (asked again after what failed is mended)
      app.catch(() => made.delete(name));
    }
    return app;
  };
  let isBuild = false;
  return {
    name: 'molstar-packed-app',
    configResolved: (config) => void (isBuild = config.command === 'build'),
    resolveId: (id) =>
      id.startsWith(ModuleId) && [...Apps, ...Object.keys(Templates)].includes(id.slice(ModuleId.length))
        ? `\0${id}`
        : null,
    async load(id) {
      if (!id.startsWith(ResolvedId)) return null;
      return `export default ${JSON.stringify(await once(id.slice(ResolvedId.length)))};`;
    },
    configureServer(server) {
      server.middlewares.use(`/${Base}`, async (req, res, next) => {
        const file = path.join(Files, decodeURIComponent(new URL(req.url!, 'http://x').pathname));
        if (!file.startsWith(Files + path.sep)) return next();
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
      if (!isBuild || !made.size) return;
      await Promise.all(made.values());
      for (const entry of await readdir(Files, { recursive: true, withFileTypes: true })) {
        if (!entry.isFile()) continue;
        const file = path.join(entry.parentPath, entry.name);
        const fileName = `${Base}/${path.relative(Files, file).split(path.sep).join('/')}`;
        this.emitFile({ type: 'asset', fileName, source: await readFile(file) });
      }
    },
  };
}
