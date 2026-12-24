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
//   (`engine-default.ts`): gzipped, against the size measured with room (794.1 and 1,239.9 kB). Graphics
//   is most of it: every pass and its shaders in both languages, the particles' levels of detail (54 of the default);
// - the plugin's minimal and default entries (`plugin-minimal.ts`, `plugin-default.ts`): the growth over the engine's
//   matching row, gzipped (+218.8 and +270.6 kB measured; the default plugin has both graphics backends in its start,
//   the engine fetches its own). The minimal composition names two canvas parts, antialiasing and
//   multi-sampling (50 kB); the minimal engine none;
// - every feature with the canvas's parts as lazy loaders (`plugin-lazy.ts`): 111.0 kB under the default engine, which has
//   them all in its start.
//
// The entries sit outside any package, so `@molstar/*` is resolved from a package that depends on the engine
// (`packages/engine/headless`), `@molstar/struct-plugin` from its own package (its exports, by name), then from the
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
const args = process.argv.slice(2);
const top = Number(args[args.indexOf('--top') + 1]) || 12;
const only = args.includes('--only') ? args[args.indexOf('--only') + 1] : undefined;
const without = args.includes('--without') ? new RegExp(args[args.indexOf('--without') + 1]) : undefined;

const kB = (n) => `${(n / 1000).toFixed(1)} kB`;
const pad = (s, n) => String(s).padEnd(n);

/** The engine's rows: a bound on the gzipped size (bytes). */
const Engine = [
  { name: 'engine, minimal', entry: 'engine-minimal.ts', bound: 840_000 },
  { name: 'engine, default', entry: 'engine-default.ts', bound: 1_300_000 },
];

/** The plugin's rows: a bound on the gzipped growth over the engine's row `over` (bytes). */
const Plugin = [
  { name: 'plugin, minimal', entry: 'plugin-minimal.ts', over: 'engine-minimal.ts', growth: 235_000 },
  { name: 'plugin, lazy parts', entry: 'plugin-lazy.ts', over: 'engine-default.ts', growth: -95_000 },
  { name: 'plugin, default', entry: 'plugin-default.ts', over: 'engine-default.ts', growth: 290_000 },
];

const all = [...Engine, ...Plugin];
if (only && !all.some((c) => c.entry === only))
  throw new Error(`--only ${only}: no such entry (${all.map((c) => c.entry).join(', ')})`);

const resolveWorkspace = {
  name: 'resolve-workspace',
  setup(b) {
    b.onResolve({ filter: /^@molstar\// }, async (a) => {
      if (a.pluginData?.skip) return;
      const from =
        a.path === '@molstar/struct-plugin' || a.path.startsWith('@molstar/struct-plugin/') ? pluginDir : resolveFrom;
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
