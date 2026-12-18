/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';

/**
 * Where an output an app's manifest names (`what`: a worker of `molstar.workers`, a file of `molstar.copy`) is written in
 * `outdir`: a file of its own there, never one outside it, never one the app writes itself (`taken`: its entry's, its
 * single file's, the outputs named before it), never in `chunks/` (the split build's)
 */
export function getOutputFile(outdir, name, taken, what) {
  const outfile = path.resolve(outdir, name);
  const relative = path.relative(outdir, outfile);
  if (!relative || relative.startsWith('..') || path.isAbsolute(relative)) {
    throw new Error(`${what} '${name}' is not a file in ${outdir}`);
  }
  if (relative.split(path.sep)[0] === 'chunks') throw new Error(`${what} '${name}' is in chunks/, the build's own`);
  if (taken.some((t) => path.resolve(outdir, t) === outfile)) {
    throw new Error(`${what} '${name}' is a file the app writes itself`);
  }
  return outfile;
}
