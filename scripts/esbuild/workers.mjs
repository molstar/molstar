/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { getOutputFile } from './outputs.mjs';

/**
 * The workers of an app's manifest (`molstar.workers`: output name to a worker), in order: a string is a classic
 * script's entry; `{ entry, type: 'module' }` a module worker, built with the app's own split ES module build (an
 * `esm` app only), so its lazy imports are chunks it alone fetches and the code it shares with the page is in shared
 * chunks.
 */
export function getWorkerSpecs(workers, { esm }) {
  return Object.entries(workers ?? {}).map(([name, spec]) => {
    if (typeof spec === 'string') return { name, entry: spec, module: false };
    if (!spec || typeof spec !== 'object' || typeof spec.entry !== 'string') {
      throw new Error(`the worker '${name}' is an entry or { entry, type }`);
    }
    const type = spec.type ?? 'classic';
    if (type !== 'classic' && type !== 'module') throw new Error(`the worker '${name}': type is classic or module`);
    if (type === 'module' && !esm) throw new Error(`the worker '${name}' is a module worker: its app's format is esm`);
    return { name, entry: spec.entry, module: type === 'module' };
  });
}

/**
 * Where the worker `name` of `molstar.workers` is written in `outdir`: a .js file of its own there (`getOutputFile`)
 */
export function getWorkerOutfile(outdir, name, taken) {
  const outfile = getOutputFile(outdir, name, taken, 'the worker');
  if (!outfile.endsWith('.js')) throw new Error(`the worker '${name}' is not a .js file`);
  return outfile;
}

/** A module worker's entry in the app's split build: its output path from `outdir`, without `.js` (esbuild's `out`). */
export function getModuleWorkerEntry(outdir, entry, outfile) {
  return { in: entry, out: path.relative(outdir, outfile).replace(/\.js$/, '').split(path.sep).join('/') };
}

/**
 * The build of a classic worker's script from the app's own options: one self-contained classic script, whatever the
 * app's format. Classic and whole: a script and a module app both start it (`new Worker(url)`), and it fetches nothing.
 */
export function getWorkerOptions(options, entry, outfile) {
  return {
    ...options,
    entryPoints: [entry],
    format: 'iife',
    globalName: undefined,
    splitting: false,
    outdir: undefined,
    entryNames: undefined,
    chunkNames: undefined,
    outfile,
  };
}
