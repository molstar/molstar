/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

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
    metafile: false,
  };
}
