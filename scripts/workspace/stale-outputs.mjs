/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import path from 'node:path';

const Output = /^(.+?)(\.d\.ts\.map|\.d\.ts|\.js\.map|\.js)$/;
const Sources = ['.ts', '.tsx', '.d.ts', '.js', '.jsx'];

/**
 * What the compiler wrote in a package's `lib` from a source that is gone (`tsc` never removes an output): a `./*` export
 * still names it, and a pack would publish it. Other files (styles, data) are left alone.
 */
export function staleOutputs(packageDir) {
  const [lib, src] = ['lib', 'src'].map((d) => path.join(packageDir, d));
  if (!fs.existsSync(lib) || !fs.existsSync(src)) return [];
  return fs
    .readdirSync(lib, { recursive: true, withFileTypes: true })
    .filter((e) => e.isFile())
    .map((e) => path.join(e.parentPath, e.name))
    .filter((file) => {
      const name = Output.exec(path.relative(lib, file))?.[1];
      return name !== undefined && !Sources.some((ext) => fs.existsSync(path.join(src, name + ext)));
    })
    .sort();
}
