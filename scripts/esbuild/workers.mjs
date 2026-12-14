/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';

/**
 * Where the worker `name` of `molstar.workers` is written in `outdir`: a script of its own there, never a file the app
 * writes itself (`taken`: its entry's, its single file's) nor one outside it
 */
export function getWorkerOutfile(outdir, name, taken) {
  const outfile = path.resolve(outdir, name);
  const relative = path.relative(outdir, outfile);
  if (!relative || relative.startsWith('..') || path.isAbsolute(relative)) {
    throw new Error(`the worker '${name}' is not a file in ${outdir}`);
  }
  if (!outfile.endsWith('.js')) throw new Error(`the worker '${name}' is not a .js file`);
  if (taken.some((t) => path.resolve(outdir, t) === outfile)) {
    throw new Error(`the worker '${name}' is a file the app writes itself`);
  }
  return outfile;
}

/**
 * The build of a worker's script (`molstar.workers` in an app's manifest) from the app's own options: one
 * self-contained classic script, whatever the app's format. Classic and whole: a script and a module app both start it
 * (`new Worker(url)`), and it fetches nothing.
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
