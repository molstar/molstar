/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';

/**
 * The files an ESM entry loads at start, the entry first: it and the chunks it imports statically, transitively
 * (esbuild's metafile; `entry` is the output's path relative to the build's working directory), and those of the modules
 * `ahead` names (sources, each a dynamic import's: the app's `molstar.preload`). Other dynamic imports are lazy chunks:
 * left out.
 */
export function startFiles(meta, entry, ahead = []) {
  const key = entry.split(path.sep).join('/');
  // an unknown entry would count 0 bytes and pass any budget
  if (!meta.outputs[key]) throw new Error(`start closure: no output '${key}' in the metafile`);
  const chunkOf = new Map(Object.entries(meta.outputs).map(([file, out]) => [out.entryPoint, file]));
  const stack = [key];
  for (const source of ahead) {
    const file = chunkOf.get(source);
    if (!file) throw new Error(`start closure: '${source}' is no chunk of its own in the metafile`);
    stack.unshift(file);
  }
  const seen = new Set();
  while (stack.length) {
    const file = stack.pop();
    const out = meta.outputs[file];
    if (seen.has(file) || !out) continue;
    seen.add(file);
    for (const i of out.imports) if (i.kind === 'import-statement' && !i.external) stack.push(i.path);
  }
  return [...seen];
}

/** The bytes of `startFiles`. */
export function startBytes(meta, entry, ahead = []) {
  return startFiles(meta, entry, ahead).reduce((bytes, file) => bytes + meta.outputs[file].bytes, 0);
}

/** Where a page asks for its start's chunks: a production build writes the links there. */
export const PreloadTag = '<!-- __MOLSTAR_PRELOAD__ -->';

/** `html` with a link for each of `files` (relative to the page) at its tag: asked for with the page, not after the entry. */
export function withPreloadLinks(html, files) {
  if (!html.includes(PreloadTag)) throw new Error(`preload links: no ${PreloadTag} in the page`);
  // a function: `$` in a name is no pattern
  return html.replace(PreloadTag, () => files.map((f) => `<link rel="modulepreload" href="./${f}">`).join('\n'));
}
