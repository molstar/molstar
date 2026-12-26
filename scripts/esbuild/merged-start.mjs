/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import crypto from 'node:crypto';
import fs from 'node:fs';
import path from 'node:path';

const Loaders = { '.ts': 'ts', '.tsx': 'tsx', '.mts': 'ts', '.js': 'js', '.jsx': 'jsx', '.mjs': 'js' };

/**
 * The modules a split build loads lazily (its metafile), as absolute paths: each dynamic import's of ES module code but
 * the build's own entries (`entries`, absolute too).
 */
export function lazyModules(meta, root, entries) {
  const own = new Set(entries.map((e) => path.resolve(e)));
  return Object.values(meta.outputs)
    .map((out) => out.entryPoint)
    .filter((source) => source && meta.inputs[source]?.format === 'esm' && path.extname(source) in Loaders)
    .map((source) => path.resolve(root, source))
    .filter((file) => !own.has(file));
}

/**
 * Makes a split build's start one chunk (viewer › The app › The start). esbuild groups modules by which entries reach
 * them, a dynamic import an entry too, so a start whose parts are shared with many lazy ones is hundreds of chunks. Here
 * each lazy module (`lazy`, of a first build: `lazyModules`) also imports `entry`, which has run by then: every one of
 * them reaches the whole start, the same for all of it, so it is one group. The code's order stays esbuild's own (cutting
 * a merged file by size broke it). The last of the build's plugins: esbuild takes the first that answers for a file, and
 * another may change it. A lazy module left out (CommonJS, or another plugin's) is right as well: what it shares is a chunk more.
 */
export function mergedStartPlugin(entry, lazy) {
  const files = new Set(lazy);
  return {
    name: 'molstar-merged-start',
    setup(build) {
      build.onLoad({ filter: /\.[cm]?[jt]sx?$/ }, async ({ path: file }) => {
        if (!files.has(file)) return undefined;
        const source = await fs.promises.readFile(file, 'utf8');
        // on the first line, so a source map's lines stay
        return { contents: `import ${JSON.stringify(entry)};${source}`, loader: Loaders[path.extname(file)] };
      });
    },
  };
}

/** Where the modules of `entry` (a source) ended up: an output's path in the metafile. */
const chunkOf = (meta, entry) => Object.keys(meta.outputs).find((file) => meta.outputs[file].inputs[entry]);

/** What a merged start cannot hold (viewer › The app › The start): thrown by name, for each would fail in the page only. */
export async function checkMergedStart(meta, texts, entry, workers, transform) {
  const start = chunkOf(meta, entry);
  // a lazy part waits for the start: a start that awaits one never ends, and the page stays blank with no error
  await transform(texts.get(start), { format: 'iife', logLevel: 'silent' }).catch((e) => {
    const at = e.errors?.[0]?.location;
    const code = at ? `: ${at.lineText.slice(Math.max(0, at.column - 60), at.column + 80)}` : '';
    throw new Error(`mergeStart: a module of the start has a top-level await${code}`, { cause: e });
  });
  for (const worker of workers) {
    const stack = [worker];
    const seen = new Set();
    while (stack.length) {
      const file = stack.pop();
      if (seen.has(file) || !meta.outputs[file]) continue;
      seen.add(file);
      stack.push(...meta.outputs[file].imports.map((i) => i.path));
    }
    if (seen.has(start))
      throw new Error(`mergeStart: ${worker} shares a lazy module with the page, whose start would run in the worker`);
  }
}

/**
 * The merged build's outputs with names that hold still (viewer › The app › The start): each lazy chunk imports the
 * start by the page's own `index.js`, whose name is no hash and which hands on the start's exports, and no chunk's hash
 * counts the start's. So a change in the start alone renames the start alone. `texts`: every output's text by its path in
 * the metafile; answers both anew.
 */
export function steadyNames(meta, texts, entry, page) {
  const start = chunkOf(meta, entry);
  const base = (file) => path.posix.basename(file);
  const chunks = Object.keys(meta.outputs).filter(
    (f) => f.endsWith('.js') && path.posix.dirname(f) === path.posix.dirname(start),
  );
  const taken = (meta.outputs[page].exports ?? []).filter((name) => meta.outputs[start].exports.includes(name));
  if (taken.length) throw new Error(`mergeStart: ${page} exports ${taken.join(', ')}, a name the start's chunk uses`);

  const toPage = `"${path.posix.relative(path.posix.dirname(start), page)}"`;
  const steady = new Map(texts);
  for (const f of chunks)
    if (f !== start)
      steady.set(
        f,
        texts.get(f).replaceAll(`"./${base(start)}"`, () => toPage),
      );
  const toStart = `./${path.posix.relative(path.posix.dirname(page), start)}`;
  steady.set(page, `export*from"${toStart}";${texts.get(page)}`);

  // a chunk's own code with the hashes in it left out, and its sources: two of the same code are two modules
  const hashOf = (file) => /-([^-]+)\.js$/.exec(base(file))[1];
  const known = new RegExp(chunks.map(hashOf).join('|'), 'g');
  const digest = (parts) =>
    crypto.createHash('sha256').update(JSON.stringify(parts)).digest('hex').slice(0, 10).toUpperCase();
  const own = new Map(
    chunks.map((f) => [f, digest([Object.keys(meta.outputs[f].inputs), steady.get(f).replace(known, '')])]),
  );
  const renamed = new Map();
  for (const f of chunks) {
    const seen = new Set();
    const visit = (file) => {
      if (seen.has(file) || !own.has(file) || (file === start && f !== start)) return;
      seen.add(file);
      for (const i of meta.outputs[file].imports) visit(i.path);
    };
    visit(f);
    renamed.set(hashOf(f), digest([...seen].map((file) => own.get(file))));
  }
  const rename = (text) => text.replace(known, (hash) => renamed.get(hash));

  const outputs = {};
  const out = new Map();
  for (const [file, text] of steady) out.set(rename(file), rename(text));
  for (const [file, of] of Object.entries(meta.outputs)) {
    const imports = of.imports.map((i) => ({
      ...i,
      path: i.path === start && file !== page && chunks.includes(file) ? page : rename(i.path),
    }));
    const name = rename(file);
    outputs[name] = { ...of, imports, bytes: out.has(name) ? Buffer.byteLength(out.get(name)) : of.bytes };
  }
  return { meta: { ...meta, outputs }, texts: out };
}
