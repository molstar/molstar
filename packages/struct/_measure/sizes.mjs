/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Struct*'s bundle sizes, in the shape of Seq*'s `packages/seq/_measure/sizes.mjs`: each entry of this folder bundled for
// the browser, minified, ESM, split, production, from the sources (the `molstar-src` condition); what loads before any
// dynamic import is measured, minified and gzipped (level 9), with the largest contributors by folder.
//
//   node packages/struct/_measure/sizes.mjs [--top 12] [--only plugin-default.ts] [--without <regular expression>]
//
// `--without` reads the source files whose path matches as empty: what a part costs, with what only it brings. Such a
// bundle does not run, and no bound is judged.
//
// Rows:
// - the bare engine (`@molstar/engine`) with its minimal spec (`engine-minimal.ts`) and its default spec
//   (`engine-default.ts`): gzipped, against the size measured with room (847.2 and 1,332.7 kB). Graphics
//   is most of it: every pass and its shaders in both languages, the particles' levels of detail (54 of the default);
// - the plugin's minimal and default entries (`plugin-minimal.ts`, `plugin-default.ts`): the growth over the engine's
//   matching row, gzipped (+327.2 and +494.2 kB measured; the default plugin has both graphics backends in its start,
//   the engine fetches its own). The minimal's bound is 2% over it. Of its last 12 kB the
//   largest answer in the call itself, so they cannot come later: a target given as data and its words (2.2), the types
//   in a MolQL expression (1.4), the loads under way and what waits for them (2.1); the rest is small changes.
//   What creation needs is in it, not in chunks it would await (plugin › Lifecycle,
//   Nothing queued): 31 kB of the minimal's (the message texts, PDB and GRO, the hierarchy presets), about 110 of the
//   default's (with them the volumes' engine part, the trajectories' readers, the transpilers), which the default engine
//   has not. The particles' engine part is a chunk (plugin › Particles): one static import of it brings 212 kB back. The minimal composition names two canvas parts, antialiasing and multi-sampling (50 kB); the
//   minimal engine none;
// - every feature with the canvas's parts as lazy loaders (`plugin-lazy.ts`): +70.8 kB over the default engine, which has
//   the canvas's parts all in its start. MolViewSpec's schemas (io-ts, 8 kB) are not in it: they load with a document;
// - the canvas alone (`viewer-canvas.ts`, `@molstar/struct-viewer/canvas`): the minimal plugin with the page's canvas and
//   ports, gzipped, against an absolute bound (1,197.3 kB measured, 14 of it the tooltip with `Hover`, the bound 2% over it for the minimal plugin's reasons; 2.5 of it the check of what a page passes and the
//   page's color followed). Why: a line of the viewer's UI imported by it costs 100 kB and more;
// - a scene in a page (`viewer-mount.ts`, `@molstar/struct-viewer/mount`): 80 kB more than the canvas alone
//   (1,277.3 kB measured). Why bounded: one import of the default entry brought 70 kB;
// - a story in a page (`viewer-story.ts`, `@molstar/struct-viewer/story`): the canvas alone with MolViewSpec, sound, the
//   text and the steps' bar. Why bounded: the root entry's bar brought the whole viewer, 245 kB;
// - a panel over that canvas (`viewer-ui.ts`, `@molstar/struct-viewer/ui`): 88 kB more before its own code loads
//   (1,285.9 kB measured). Why bounded: one import of the viewer's list of parts brought 112 kB, twice; the shell's view
//   frame for a lazy view brought the menus and the card, 11 kB;
// - the parts with no `mount` (`parts-alone.ts`, `@molstar/parts-extension/parts`): the values and their checks. Why
//   bounded: one value imported from the plugin's index brought the plugin, 817 kB;
// - a script in a page (`script-mount.ts`, `@molstar/command-language-extension/mount`): 6 kB more than a scene in a page
//   (1,281.5 kB measured, the bound 2% over it), 1 of it the scripts' own: the rest is what the languages' chunk uses of
//   modules in the start. One import of `@molstar/struct-plugin/extension` in the start put 6 kB there, `describe()`'s;
//   It names each feature by its own path: `@molstar/struct-plugin/default` put 18 kB more in the start (a bundler makes
//   an entry of every `import()` it reads, of features nobody uses too, and shares their modules with the start);
// - the scripts with no `mount` (`scripts-alone.ts`, `@molstar/command-language-extension/scripts`): 0.5 kB.
//
// The entries sit outside any package, so `@molstar/*` is resolved from a package that depends on the engine
// (`packages/engine/headless`), `@molstar/struct-plugin` and `@molstar/struct-viewer` from their own package (its exports, by name), then from the
// importer's own folder.

import { build } from 'esbuild';
import { existsSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { gzipSync } from 'node:zlib';

const here = dirname(fileURLToPath(import.meta.url));
const root = join(here, '../../..');
const resolveFrom = join(root, 'packages/engine/headless');
const pluginDir = join(root, 'packages/struct/plugin');
const viewerDir = join(root, 'packages/struct/viewer');
const partsDir = join(root, 'packages/extensions/parts');
const commandsDir = join(root, 'packages/extensions/command-language');
const args = process.argv.slice(2);
const top = Number(args[args.indexOf('--top') + 1]) || 12;
const only = args.includes('--only') ? args[args.indexOf('--only') + 1] : undefined;
const without = args.includes('--without') ? new RegExp(args[args.indexOf('--without') + 1]) : undefined;

const kB = (n) => `${(n / 1000).toFixed(1)} kB`;
const pad = (s, n) => String(s).padEnd(n);

/** The engine's rows: a bound on the gzipped size (bytes). */
const Engine = [
  { name: 'engine, minimal', entry: 'engine-minimal.ts', bound: 864_000 },
  { name: 'engine, default', entry: 'engine-default.ts', bound: 1_359_000 },
];

/** The plugin's rows: a bound on the gzipped growth over the engine's row `over` (bytes). */
const Plugin = [
  { name: 'plugin, minimal', entry: 'plugin-minimal.ts', over: 'engine-minimal.ts', growth: 334_000 },
  { name: 'plugin, lazy parts', entry: 'plugin-lazy.ts', over: 'engine-default.ts', growth: 80_000 },
  { name: 'plugin, default', entry: 'plugin-default.ts', over: 'engine-default.ts', growth: 504_000 },
];

/** The viewer's rows: a bound on the gzipped size (bytes). */
const Viewer = [
  { name: 'canvas alone', entry: 'viewer-canvas.ts', bound: 1_221_000 },
  { name: 'a scene in a page', entry: 'viewer-mount.ts', bound: 1_303_000 },
  { name: 'a story in a page', entry: 'viewer-story.ts', bound: 1_321_000 },
  { name: 'a panel alone', entry: 'viewer-ui.ts', bound: 1_312_000 },
  { name: 'parts alone', entry: 'parts-alone.ts', bound: 12_000 },
  { name: 'a script in a page', entry: 'script-mount.ts', bound: 1_307_000 },
  { name: 'scripts alone', entry: 'scripts-alone.ts', bound: 3_000 },
];

const all = [...Engine, ...Plugin, ...Viewer];
if (only && !all.some((c) => c.entry === only))
  throw new Error(`--only ${only}: no such entry (${all.map((c) => c.entry).join(', ')})`);

const resolveWorkspace = {
  name: 'resolve-workspace',
  setup(b) {
    b.onResolve({ filter: /^@molstar\// }, async (a) => {
      if (a.pluginData?.skip) return;
      const from =
        a.path === '@molstar/struct-plugin' || a.path.startsWith('@molstar/struct-plugin/')
          ? pluginDir
          : a.path.startsWith('@molstar/struct-viewer/') || a.path.startsWith('@molstar/ui/')
            ? viewerDir
            : a.path.startsWith('@molstar/parts-extension/')
              ? partsDir
              : a.path.startsWith('@molstar/command-language-extension/')
                ? commandsDir
                : resolveFrom;
      const r = await b.resolve(a.path, { resolveDir: from, kind: a.kind, pluginData: { skip: true } });
      return r.errors.length
        ? b.resolve(a.path, { resolveDir: a.resolveDir, kind: a.kind, pluginData: { skip: true } })
        : r;
    });
  },
};

/** The files `--without` names, read as empty: what they and what only they import cost. */
const leaveOut = {
  name: 'leave-out',
  setup(b) {
    b.onLoad({ filter: without ?? /^$/ }, () => ({ contents: 'module.exports = {}', loader: 'js' }));
  },
};

const bundle = (entry) =>
  build({
    entryPoints: [join(here, entry)],
    bundle: true,
    minify: true,
    format: 'esm',
    platform: 'browser',
    conditions: ['molstar-src'],
    define: { 'process.env.NODE_ENV': '"production"' },
    write: false,
    metafile: true,
    logLevel: without ? 'silent' : 'error',
    absWorkingDir: root,
    splitting: true,
    outdir: join(here, 'out'),
    plugins: without ? [leaveOut, resolveWorkspace] : [resolveWorkspace],
  });

/** The chunks a split build loads before any dynamic import: the entry and what it imports statically, transitively. */
function loaded(meta) {
  const entry = Object.keys(meta.outputs).find((k) => meta.outputs[k].entryPoint?.includes('_measure/'));
  const out = new Set([entry]);
  for (const k of out)
    for (const i of meta.outputs[k].imports) if (i.kind === 'import-statement' && !i.external) out.add(i.path);
  return [...out];
}

/** The bytes each input of the chunks loaded first contributes, grouped by its first `depth` path segments. */
function contributors(meta, depth) {
  const groups = new Map();
  for (const k of loaded(meta))
    for (const [f, v] of Object.entries(meta.outputs[k].inputs)) {
      const key = f
        .replace(/^packages\//, '')
        .replace(/node_modules\/\.pnpm\/[^/]+\/node_modules\//, 'npm:')
        .split('/')
        .slice(0, depth)
        .join('/');
      groups.set(key, (groups.get(key) ?? 0) + v.bytesInOutput);
    }
  return [...groups].sort((a, b) => b[1] - a[1]);
}

/** Measures an entry; undefined when it does not exist (a plugin entry CORE has not added). */
async function measure(entry) {
  if (!existsSync(join(here, entry))) return undefined;
  const r = await bundle(entry);
  const first = loaded(r.metafile);
  const code = Buffer.concat(first.map((k) => r.outputFiles.find((f) => f.path === join(root, k)).contents));
  const lazy = Object.entries(r.metafile.outputs)
    .filter(([k]) => !first.includes(k) && k.endsWith('.js'))
    .reduce((s, [, o]) => s + o.bytes, 0);
  return { min: code.length, gzip: gzipSync(code, { level: 9 }).length, lazy, meta: r.metafile };
}

const measured = new Map();
for (const c of all) {
  // a plugin row needs the engine's row it is judged over, whatever `--only` names
  const needed = !only || c.entry === only || all.some((d) => d.entry === only && d.over === c.entry);
  if (needed) measured.set(c.entry, await measure(c.entry));
}

console.log(
  `${pad('entry', 20)}${pad('minified', 12)}${pad('gzip', 12)}${pad('lazy', 12)}${pad('bound (gzip)', 22)}result`,
);
let failed = false;
const shown = [];
for (const c of all) {
  if (only && c.entry !== only) continue;
  const m = measured.get(c.entry);
  if (!m) {
    console.log(
      `${pad(c.name, 20)}${pad('not built', 12)}${pad('', 12)}${pad('', 12)}${pad(`<= +${kB(c.growth)} over engine`, 22)}-`,
    );
    continue;
  }
  shown.push({ ...c, m });
  let bound;
  let ok;
  if (c.bound !== undefined) {
    bound = `< ${kB(c.bound)}`;
    ok = m.gzip < c.bound;
  } else {
    const base = measured.get(c.over);
    const growth = m.gzip - base.gzip;
    bound = `${growth < 0 ? '-' : '+'}${kB(Math.abs(growth))} <= +${kB(c.growth)}`;
    ok = growth <= c.growth;
  }
  if (!ok && !without) failed = true;
  console.log(
    `${pad(c.name, 20)}${pad(kB(m.min), 12)}${pad(kB(m.gzip), 12)}${pad(kB(m.lazy), 12)}${pad(bound, 22)}${without ? 'not judged' : ok ? 'pass' : 'FAIL'}`,
  );
}

for (const r of shown) {
  console.log(`\n${r.name}: largest contributors (minified bytes in the output)`);
  for (const [k, v] of contributors(r.m.meta, 4).slice(0, top)) console.log(`  ${pad(kB(v), 10)}${k}`);
}

if (failed) process.exitCode = 1;
