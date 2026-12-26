/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The size of `@molstar/ui`'s doors, what a page that takes one part loads (an icon, a button, a tree, the commands, a
// form, the headless models `@molstar/struct-plugin` imports, the shell, the stage): each entry of this folder bundled
// for the browser, minified, ESM, split, from the sources (the `molstar-src` condition), and the table of its size,
// minified and gzipped, against its bound, with the largest contributors (by folder, from esbuild's metafile).
//
//   node packages/ui/core/_measure/sizes.mjs [--top 8] [--only commands.ts]
//
// Bounds: the size measured (minified) with 5 to 10 % room, so what is planned fits and a library or a set pulled in by an
// import does not. A bound that is passed is a question first (`--top 40` says what came in): it is raised with its
// reason, or the import goes. `@molstar/core`'s part is counted: a host without the plugin pays it.

import { build } from 'esbuild';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { gzipSync } from 'node:zlib';

const here = dirname(fileURLToPath(import.meta.url));
const root = join(here, '../../../..');
const args = process.argv.slice(2);
const top = Number(args[args.indexOf('--top') + 1]) || 8;
const only = args.includes('--only') ? args[args.indexOf('--only') + 1] : undefined;

/** The doors: an entry of this folder and its bound, bytes (minified), over the size measured (in the comment). */
const AllCases = [
  // 2.7 kB: the glyph's drawing, its style, one icon; the set is 23 kB more
  { name: 'one icon', entry: 'icon.ts', target: 2_900 },
  // 3.5 kB: a picture's sizes, print and formats, a crop's box: no DOM, nothing of core but a clamp
  { name: 'picture, no DOM', entry: 'picture.ts', target: 3_750 },
  // 48.3 kB: the DOM runtime and the reactive core are most of it, then the field's edit and the crop
  { name: 'crop', entry: 'crop.ts', target: 49_200 },
  // 49.8 kB, most of it the DOM runtime, about 4 the look at work, its wait and its sheet (action §5): its icon may be any name, the set of them (23) loaded when one needs it
  { name: 'button', entry: 'button.ts', target: 51_500 },
  // the same, its press an action (action §1) and no source: what reads one that names a command is an interface
  { name: 'button with an action', entry: 'action.ts', target: 51_500 },
  // 105.8 kB, no set of icons; the rows' cut text with it (3.5: its sheet and where a line may end)
  { name: 'tree', entry: 'tree.ts', target: 109_000 },
  // 121.0 kB, about 4 of it the look at work (action §5), of it the scroll area whole (6.5, the popover's and the menu's; the tip has none), the cut text (3.5) and
  // the set of icons, which a menu opened on its own brings (22; `open-menu.tsx` has none), its load on demand 0.5: no
  // shell, no commands (popover §1)
  { name: 'tip, popover, menu', entry: 'floating.ts', target: 124_000 },
  // 98.5 kB, 4 of it runs told from the press and edits stopped or turned back on their way (commands §4.7, §4.8), all the layer's own and the reactive core: no params library (commands §2.7), which alone is about 90 kB
  { name: 'commands alone', entry: 'commands.ts', target: 101_000 },
  // 333.4 kB: core's params with what they import (vectors, colors, assets: about 90 kB) and every control
  { name: 'params form', entry: 'form.ts', target: 342_000 },
  // 245.3 kB: the commands (4 more, as above), the form's model with core's params, the history, the log, the status and a picture's sizes
  // and formats (1.8). Above 220 for the
  // reader of core's params (3.5), the catalogue (2.0), one way to build a run's arguments and what a pick reports
  // (manager and `arguments`, 3.8), fields (0.7), the search's tiers (0.8),
  // and above 240 for a task's wait in the status and the log's entry read whole (1.5)
  { name: 'headless models', entry: 'models.ts', target: 250_000 },
  // 100.4 kB with no part, 122.1 with all of the shell's own (shell §2.2)
  { name: 'shell model, no part', entry: 'shell-core.ts', target: 102_000 },
  { name: 'shell model, all parts', entry: 'shell-parts.ts', target: 124_000 },
  // 286.3 kB, 100 of it the model: the docked views, their menus and the main area; what every app that mounts a shell pays
  { name: 'shell, core', entry: 'shell-view-core.ts', target: 291_000 },
  // 299.8 kB: 13.5 more for the windows, their model and view
  { name: 'shell, core, windows', entry: 'shell-view-windows.ts', target: 304_500 },
  // 291.7 kB, every part drawn (each its own sheet: 2.4 of names; a folded edge at either side: 0.8; a band's buttons kept off other bands, Put back and the compact bar's room: 2.2), the scroll area and the cut text with it, without the drag: its chunk (`dock-session.tsx`) loads by the first press (shell §3.10), listed apart
  { name: 'shell view', entry: 'shell-view.ts', target: 296_000, lazy: true },
  // 209.0 kB, about 4 the look at work (action §5), no set of icons, the scroll area and the cut text with it: the stage and its chrome, its subject always loaded; what floats follows its anchor (4)
  { name: 'stage view', entry: 'stage-view.ts', target: 212_500 },
];

const Cases = only ? AllCases.filter((c) => c.entry === only) : AllCases;
if (!Cases.length) throw new Error(`--only ${only}: no such entry (${AllCases.map((c) => c.entry).join(', ')})`);

const kB = (n) => `${(n / 1000).toFixed(1)} kB`;
const pad = (s, n) => String(s).padEnd(n);

const bundle = (entry) =>
  build({
    entryPoints: [join(here, entry)],
    bundle: true,
    minify: true,
    format: 'esm',
    platform: 'browser',
    conditions: ['molstar-src'],
    write: false,
    metafile: true,
    logLevel: 'error',
    absWorkingDir: root,
    splitting: true,
    outdir: join(here, 'out'),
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
    for (const [file, v] of Object.entries(meta.outputs[k].inputs)) {
      const key = file
        .replace(/^packages\//, '')
        .split('/')
        .slice(0, depth)
        .join('/');
      groups.set(key, (groups.get(key) ?? 0) + v.bytesInOutput);
    }
  return [...groups].sort((a, b) => b[1] - a[1]);
}

const rows = [];
for (const c of Cases) {
  const r = await bundle(c.entry);
  const chunks = loaded(r.metafile).map((k) => r.outputFiles.find((f) => f.path === join(root, k)).contents);
  const code = Buffer.concat(chunks);
  // the chunks only a dynamic import loads (a case with `lazy`), listed apart
  const first = new Set(loaded(r.metafile));
  const later = c.lazy
    ? Object.keys(r.metafile.outputs)
        .filter((k) => !first.has(k))
        .map((k) => r.outputFiles.find((f) => f.path === join(root, k)).contents)
    : [];
  const lazy = Buffer.concat(later);
  rows.push({
    ...c,
    min: code.length,
    gzip: gzipSync(code, { level: 9 }).length,
    lazyMin: lazy.length,
    lazyGzip: gzipSync(lazy, { level: 9 }).length,
    meta: r.metafile,
  });
}

console.log(`${pad('entry', 22)}${pad('minified', 12)}${pad('gzip', 12)}${pad('bound', 12)}result`);
for (const r of rows)
  console.log(
    `${pad(r.name, 22)}${pad(kB(r.min), 12)}${pad(kB(r.gzip), 12)}${pad(`< ${kB(r.target)}`, 12)}${r.min < r.target ? 'pass' : 'FAIL'}`,
  );
for (const r of rows.filter((r) => r.lazy))
  console.log(
    `${pad(`  ${r.name}: lazy`, 22)}${pad(kB(r.lazyMin), 12)}${pad(kB(r.lazyGzip), 12)}(loaded after, not counted)`,
  );
if (rows.some((r) => r.min >= r.target)) process.exitCode = 1;

for (const r of rows) {
  console.log(`\n${r.name}: largest contributors (minified bytes in the output)`);
  for (const [k, v] of contributors(r.meta, 4).slice(0, top)) console.log(`  ${pad(kB(v), 10)}${k}`);
}
