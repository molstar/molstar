/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { cp, mkdir, readdir, readFile, rm, writeFile } from 'node:fs/promises';
import path from 'node:path';
import { gzipSync } from 'node:zlib';
import type { Plugin } from 'vite';
// (the command's sources are checked with the Storybook's, and read the features' types)
import type {} from '@molstar/struct-plugin/default';
import { buildViewFiles } from '../../scripts/view-distribution.mjs';
import { monorepoRoot } from '../packages.js';

// The guides' apps, packed by `molstar-app` as the Storybook runs or is built: the slides show the package itself, its
// sizes and what the command said. Each is made once, when a guide first asks for it (`virtual:packed-app/<example>`).
// Two examples are packed in ways of their own: `double-helix`, one page made three ways, and `gramicidin-tour`, an exported
// scene with the viewer it is from.

const ModuleId = 'virtual:packed-app/';
const ResolvedId = `\0${ModuleId}`;
/** Where its files are, beside the Storybook's page. */
const Base = 'packed-app';
const Cache = path.join(monorepoRoot, 'storybook/node_modules/.cache/packed-app');
const Files = path.join(Cache, 'files');
/** Of `examples/`; and the templates as `molstar-app new` writes them, with the entry each reads. */
const Apps: readonly string[] = ['p53-variants', 'hemoglobin-exhibit', 'vitamin-a-lesson', 'imatinib-talk'];
/** What is pressed as an app is checked, for a guide that shows what the command says of it. */
const Pressed: Readonly<Record<string, readonly string[]>> = {
  'vitamin-a-lesson': ['What holds it in there?', 'Through a water?'],
};
const Templates: Readonly<Record<string, { readonly template: 'app' | 'story'; readonly entry: string }>> = {
  'lysozyme-places': { template: 'app', entry: '1hew' },
  'streptavidin-story': { template: 'story', entry: '1stp' },
};
/** Entries under another name in `data/examples`. */
const EntryFiles: Readonly<Record<string, string>> = { '1cbs': '1cbs_full' };
/** From this repository: neither a build nor a guide needs the network. */
const readEntries = (ids: readonly string[]) =>
  Promise.all(
    ids.map(async (entry) => ({
      address: `https://www.ebi.ac.uk/pdbe/entry-files/download/${entry}.bcif`,
      bytes: new Uint8Array(
        await readFile(path.join(monorepoRoot, `data/examples/${EntryFiles[entry] ?? entry}.bcif`)),
      ),
      entry,
    })),
  );

const Types: Record<string, string> = {
  '.html': 'text/html; charset=utf-8',
  '.js': 'text/javascript',
  '.css': 'text/css',
  '.json': 'application/json',
  '.zip': 'application/zip',
  '.svg': 'image/svg+xml',
  '.webp': 'image/webp',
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

/** The last: the canvas before its look was corrected. */
export type HelixWay = 'ready-made' | 'parts' | 'canvas' | 'canvas-first';
/** `double-helix`: the page as it is, and with its picture drawn at once, each way. */
export interface PackedHelix {
  /** Behind its still, as modules. */
  readonly page: PackedForm;
  /** What of `page` a reader loads who leaves the still alone. */
  readonly first: number;
  readonly ways: Readonly<Record<HelixWay, PackedForm & { readonly packed: string }>>;
  /** The ready-made one as one HTML file, and with all of Mol*. */
  readonly html: PackedForm;
  readonly full: Pick<PackedForm, 'size' | 'gzipped'> & { readonly packed: string };
}
/** `gramicidin-tour`: a scene in the viewer, exported, and made an app. */
export interface PackedTour {
  readonly viewer: string;
  /** The exported page, as it was unzipped, and what the viewer said is in it. */
  readonly exported: string;
  readonly exportedSize: number;
  readonly items: readonly { readonly name: string; readonly size: number }[];
  /** Its page. */
  readonly html: string;
  readonly app: PackedForm;
  readonly zip: PackedForm;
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

/** The command, its Mol* of this repository, and where a file of an app goes. */
async function tools(name: string) {
  const cli = await import('@molstar/app-cli').catch((e) => {
    throw new Error(
      `The guides' apps are packed by the built @molstar/app-cli: run \`npx tsc -b cli/app\` first. ${e}`,
    );
  });
  molstarFiles ??= buildMolstar();
  molstarFiles.catch(() => (molstarFiles = undefined));
  return { ...cli, molstar: await molstarFiles, at: (file: string) => path.join(Files, name, file) };
}

const formOf = (name: string, r: { out: string; size: number; gzipped: number }): PackedForm => {
  const file = path.basename(r.out);
  return { address: `${Base}/${name}/${file}${/\.\w+$/.test(file) ? '' : '/index.html'}`, ...sizesOf(r) };
};
const sizesOf = ({ size, gzipped }: { size: number; gzipped: number }) => ({ size, gzipped });

async function make(name: string): Promise<PackedApp> {
  const { check, checkWords, newApp, pack, packWords, molstar, at } = await tools(name);
  const from = Templates[name];
  const app = from ? path.join(Cache, 'new', name) : path.join(monorepoRoot, 'examples', name, 'app');
  if (from) {
    await mkdir(app, { recursive: true });
    for (const [file, bytes] of await newApp(from.template)) await writeFile(path.join(app, file), bytes);
  }
  const run = (out: string, layout: 'file' | 'modules' = 'file') =>
    pack({ app, out: at(out), layout, molstar, entries: readEntries, ...(from ? { data: [from.entry] } : {}) });
  const reports = await Promise.all([run('site'), run(`${name}.zip`), run(`${name}.html`), run('modules', 'modules')]);
  const [folder, zip, page, modules] = reports.map((r) => formOf(name, r));
  const said = (text: string) => text.replaceAll(at('site'), name).replaceAll(at(`${name}.zip`), `${name}.zip`);
  const checked = await check({ page: at('site'), press: Pressed[name] }).then(
    (r) => ({ checked: said(checkWords(r)) }),
    (e: Error) => ({ uncheckable: e.message }),
  );
  return { folder, zip, page, modules, packed: said(packWords(reports[1])), ...checked };
}

/** What a page loads as it opens, gzipped as servers send it: the files it names, and those that they do. */
async function firstLoad(folder: string): Promise<number> {
  const Named: Readonly<Record<string, RegExp>> = {
    '.html': /\s(?:src|href)="([^"#:]+)"/g,
    '.css': /url\(["']?([^"'):]+)/g,
    // (an `import()` waits for its line to run)
    '.js': /(?:^|[;}\s])(?:import|export)\b[^"'`();]*["'](\.[^"']+)["']/g,
  };
  const asked = new Set(['index.html']);
  let size = 0;
  for (const file of asked) {
    const bytes = await readFile(path.join(folder, file));
    const type = path.extname(file);
    size += type === '.webp' ? bytes.length : gzipSync(bytes).length;
    if (Named[type])
      for (const [, named] of bytes.toString().matchAll(Named[type]))
        asked.add(path.posix.join(path.posix.dirname(file), named));
  }
  return size;
}

async function makeHelix(): Promise<PackedHelix> {
  const name = 'double-helix';
  const { pack, packWords, molstar, at } = await tools(name);
  const { makeWays } = await import('@molstar/double-helix-example/scripts/ways.mjs');
  const folders: Record<HelixWay, string> = await makeWays();
  // (the packages it bundles as they are in the sources, built or not)
  const all = { molstar, conditions: ['molstar-src'], source: false };
  const way = async (w: HelixWay) => {
    const r = await pack({ ...all, app: folders[w], out: at(w) });
    return { ...formOf(name, r), packed: packWords(r).replaceAll(at(w), name) };
  };
  const app = path.join(monorepoRoot, 'examples', name, 'app');
  const out = path.join(Cache, `${name}-full`);
  const [page, html, full, readyMade, parts, canvas, canvasFirst] = await Promise.all([
    pack({ ...all, app, out: at('page'), layout: 'modules' }),
    pack({ ...all, app: folders['ready-made'], out: at(`${name}.html`) }),
    pack({ ...all, app: folders['ready-made'], out, full: true }),
    way('ready-made'),
    way('parts'),
    way('canvas'),
    way('canvas-first'),
  ]);
  return {
    page: formOf(name, page),
    first: await firstLoad(at('page')),
    ways: { 'ready-made': readyMade, parts, canvas, 'canvas-first': canvasFirst },
    html: formOf(name, html),
    full: { ...sizesOf(full), packed: packWords(full).replaceAll(out, name) },
  };
}

async function makeTour(): Promise<PackedTour> {
  const name = 'gramicidin-tour';
  const { check, checkWords, pack, molstar, at } = await tools(name);
  const { makeApp, writeRuntime } = await import('@molstar/gramicidin-tour-example/scripts/app.mjs');
  const { viewer, exported, app, items, file } = await makeApp({ molstar });
  await cp(exported, at('exported'), { recursive: true });
  const [site, zip] = await Promise.all([
    pack({ app, out: at('site'), molstar, source: false }),
    pack({ app, out: at(`${name}.zip`), molstar, source: false }),
    pack({ app: viewer, out: at('viewer'), layout: 'modules', molstar, conditions: ['molstar-src'], source: false }),
  ]);
  await writeRuntime(at('viewer/page'), { molstar });
  const press = ['A hole right through', 'Six bonds in the middle'];
  const checked = await check({ page: at('site'), press }).then(
    (r) => ({ checked: checkWords(r).replaceAll(at('site'), name) }),
    (e: Error) => ({ uncheckable: e.message }),
  );
  return {
    viewer: `${Base}/${name}/viewer/index.html`,
    exported: `${Base}/${name}/exported/index.html`,
    exportedSize: file.bytes.length,
    items,
    html: await readFile(at('exported/index.html'), 'utf8'),
    app: formOf(name, site),
    zip: formOf(name, zip),
    ...checked,
  };
}

/** By name; the rest are packed alike (`make`). */
const Own: Readonly<Record<string, () => Promise<object>>> = {
  'double-helix': makeHelix,
  'gramicidin-tour': makeTour,
};

export function packedAppPlugin(): Plugin {
  const made = new Map<string, Promise<object>>();
  const once = (name: string) => {
    let app = made.get(name);
    if (!app) {
      app = Own[name]?.() ?? make(name);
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
      id.startsWith(ModuleId) &&
      [...Apps, ...Object.keys(Templates), ...Object.keys(Own)].includes(id.slice(ModuleId.length))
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
