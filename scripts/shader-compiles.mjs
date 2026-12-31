/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What the shader variants (`tests/src/shader-variants`) compile in Chrome (Playwright, the installed one), told apart
// by content, and the time each takes alone with no cache having it. Run on an otherwise idle machine where it times.
//
// usage: node scripts/shader-compiles.mjs [--profiles webgpu,webgl2] [--sources presets,mvs,mesoscale,features,kernels]
//                                         [--time <n>|all] [--runs 1] [--names <regular expression>] [--top 25]
//                                         [--shared] [--out <file.json>] [--no-build]
//
//   --sources   also `define axes` and `canvas axes`: minutes each
//   --time      times that many of each program's variant, or all; none by default
//   --names     times only what the name matches (`<program> <variant>`)
//   --shared    times pipelines of one text one after the other, the text the same for them: what a state of its own costs
//
// Counted: what was made (`made`), how many of them differ (`unique`: shader text, layouts, constants and state) and
// how many texts they have. Timed: each on a context of its own that compiles nothing else, one after the other (what
// compiles together reads alike), its text made another each time (Chrome's cache and the driver's, both on disk).

import fs from 'node:fs';
import http from 'node:http';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import * as esbuild from 'esbuild';
import { chromium } from 'playwright';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const args = process.argv.slice(2).filter((a) => a !== '--');
const value = (name, fallback) => {
  const i = args.indexOf(name);
  return i >= 0 ? args[i + 1] : fallback;
};
const profiles = value('--profiles', 'webgpu,webgl2').split(',');
const sources = value('--sources', 'presets,mvs,mesoscale,features,kernels').split(',');
const timed = value('--time');
const runs = Number(value('--runs', '1'));
const names = value('--names') ? new RegExp(value('--names')) : undefined;
const top = Number(value('--top', '25'));
const shared = args.includes('--shared');
const out = value('--out');

const outdir = path.join(root, 'tests/build/shader-compiles');
if (!args.includes('--no-build')) {
  await esbuild.build({
    absWorkingDir: root,
    entryPoints: [path.join(root, 'tests/src/shader-variants/page.ts')],
    tsconfig: path.join(root, 'tests/tsconfig.json'),
    outfile: path.join(outdir, 'index.js'),
    bundle: true,
    platform: 'browser',
    format: 'iife',
    conditions: ['molstar-src', 'import', 'default'],
    external: ['crypto', 'fs', 'path', 'stream'],
    define: {
      'process.env.NODE_ENV': '"production"',
      'process.env.DEBUG': 'false',
      __MOLSTAR_PLUGIN_VERSION__: '"(shader compiles)"',
      __MOLSTAR_BUILD_TIMESTAMP__: '0',
    },
    logLevel: 'warning',
  });
  fs.writeFileSync(
    path.join(outdir, 'index.html'),
    '<!doctype html><meta charset="utf-8"><script src="index.js"></script>',
  );
}

const mime = { '.html': 'text/html', '.js': 'text/javascript', '.json': 'application/json' };
const server = http.createServer((req, res) => {
  const file = path.resolve(root, `.${decodeURIComponent(new URL(req.url, 'http://localhost').pathname)}`);
  if (!file.startsWith(root + path.sep) || !fs.existsSync(file) || !fs.statSync(file).isFile()) {
    return void res.writeHead(404).end();
  }
  res.writeHead(200, { 'content-type': mime[path.extname(file)] ?? 'application/octet-stream' });
  fs.createReadStream(file).pipe(res);
});
await new Promise((resolve) => server.listen(0, '127.0.0.1', resolve));

const sum = (a) => a.reduce((x, y) => x + y, 0);
const median = (a) => [...a].sort((x, y) => x - y)[a.length >> 1];
const print = (rows) => {
  const widths = rows[0].map((_, i) => Math.max(...rows.map((r) => String(r[i]).length)));
  for (const r of rows) {
    console.log(r.map((c, i) => (i ? String(c).padStart(widths[i]) : String(c).padEnd(widths[i]))).join('  '));
  }
};
const count = (list) => [list.length, new Set(list.map((c) => c.key)).size, new Set(list.map((c) => c.text)).size];
const groupBy = (list, by) => {
  const groups = new Map();
  for (const c of list) groups.set(by(c), [...(groups.get(by(c)) ?? []), c]);
  return [...groups];
};

const result = {};
for (const profile of profiles) {
  // a browser a profile: a cache on disk of its own, empty
  const browser = await chromium.launch({
    channel: 'chrome',
    args: ['--enable-gpu', '--ignore-gpu-blocklist', '--enable-unsafe-webgpu', '--enable-webgpu-developer-features'],
  });
  try {
    const page = await browser.newPage();
    page.on('pageerror', (e) => console.error(String(e)));
    await page.goto(`http://127.0.0.1:${server.address().port}/tests/build/shader-compiles/index.html`);
    const counted = await page.evaluate(([p, s]) => window.shaderCompiles.count(p, s), [profile, sources]);
    const { compiled, parts, problems } = counted;
    console.log(`\n${profile}`);
    for (const p of problems) console.log(`  problem: ${p}`);
    print([
      ['source', 'made', 'unique', 'texts'],
      ...parts.map((p) => [p.name, ...count(compiled.slice(p.from, p.to))]),
      ['all', ...count(compiled)],
    ]);
    print([
      ['variant', 'made', 'unique', 'texts'],
      ...groupBy(compiled, (c) => c.variant || '(none)')
        .sort((a, b) => b[1].length - a[1].length)
        .map(([variant, list]) => [variant, ...count(list)]),
    ]);

    if (timed !== undefined) {
      const seen = new Set();
      const perVariant = new Map();
      const indices = [];
      for (const [i, c] of compiled.entries()) {
        const label = `${c.name} ${c.variant}`.trim();
        if (seen.has(c.key) || (names && !names.test(label))) continue;
        seen.add(c.key);
        const n = perVariant.get(label) ?? 0;
        if (timed !== 'all' && n >= Number(timed)) continue;
        perVariant.set(label, n + 1);
        indices.push(i);
      }
      const times = new Map(indices.map((i) => [i, []]));
      const known = new Set();
      for (let run = 0; run < runs; ++run) {
        // numbers no earlier run had: what the driver keeps on disk outlives the browser
        const unique = (Date.now() % 100_000_000) + run * indices.length * 2;
        // (of one text the same first in every run)
        const order = run % 2 && !shared ? [...indices].reverse() : indices;
        const t = await page.evaluate(
          ([p, i, u, s]) => window.shaderCompiles.time(p, i, u, s),
          [profile, order, unique, shared],
        );
        for (const p of t.problems) console.log(`  problem: ${p}`);
        for (const { index, ms, known: again, error } of t.times) {
          if (again) known.add(index);
          if (error) console.log(`  failed: ${compiled[index].name} ${compiled[index].variant}: ${error}`);
          else times.get(index).push(ms);
        }
      }
      const rows = [...times]
        .filter(([, ms]) => ms.length)
        .map(([i, ms]) => ({ ...compiled[i], known: known.has(i), ms: median(ms), all: ms }))
        .sort((a, b) => b.ms - a.ms);
      const ms = rows.map((r) => r.ms);
      console.log(
        `timed ${rows.length}: ${(sum(ms) / 1000).toFixed(1)} s in all, median ${median(ms)?.toFixed(0)} ms, ` +
          `${ms.filter((t) => t > 200).length} over 200 ms`,
      );
      if (shared) {
        for (const [is, list] of groupBy(rows, (r) =>
          r.known ? 'of a text compiled before' : 'the first of a text',
        )) {
          const ms = list.map((r) => r.ms);
          console.log(`  ${is}: ${list.length}, ${(sum(ms) / 1000).toFixed(1)} s, median ${median(ms).toFixed(0)} ms`);
        }
      }
      print([
        ['slowest', 'ms', 'runs'],
        ...rows
          .slice(0, top)
          .map((r) => [`${r.name} ${r.variant}`.trim(), r.ms.toFixed(0), r.all.map((t) => t.toFixed(0)).join(' ')]),
      ]);
      counted.times = rows;
    }
    result[profile] = counted;
  } finally {
    await browser.close();
  }
}
server.close();
if (out) fs.writeFileSync(out, JSON.stringify(result));
