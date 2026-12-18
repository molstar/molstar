/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';
import { createRequire } from 'node:module';
import path from 'node:path';

/** A package specifier's name and the path after it: `@scope/name/a/b.wasm` → `@scope/name`, `a/b.wasm`. */
export function splitPackagePath(specifier) {
  const parts = specifier.split('/');
  const n = specifier.startsWith('@') ? 2 : 1;
  return { name: parts.slice(0, n).join('/'), subpath: parts.slice(n).join('/') };
}

/** The folder of the package `name` as the app at `appDir` resolves it (its own `node_modules`, then its parents'). */
export function findPackageDir(appDir, name) {
  const require = createRequire(path.join(appDir, 'package.json'));
  for (const modules of require.resolve.paths(name) ?? []) {
    const dir = path.join(modules, name);
    if (fs.existsSync(path.join(dir, 'package.json'))) return fs.realpathSync(dir);
  }
  return undefined;
}

/**
 * A file of `molstar.copy` (output name to `<package>/<path>`): a file of a package the app declares in its
 * `dependencies`, copied beside the app's entries under that name, so a page or a worker reaches it at a stable URL (a
 * library's `.wasm`, handed to its init). Returns the file and its package's folder (for its licence).
 */
export function resolveCopy(appDir, manifest, name, specifier) {
  const { name: pkg, subpath } = splitPackagePath(specifier);
  if (!pkg || !subpath) throw new Error(`the copy '${name}': '${specifier}' is not <package>/<path>`);
  if (!manifest.dependencies?.[pkg]) {
    throw new Error(`the copy '${name}': ${pkg} is not in the app's dependencies`);
  }
  const packageDir = findPackageDir(appDir, pkg);
  if (!packageDir) throw new Error(`the copy '${name}': ${pkg} is not installed`);
  const from = path.resolve(packageDir, subpath);
  if (path.relative(packageDir, from).startsWith('..')) throw new Error(`the copy '${name}': outside ${pkg}`);
  if (!fs.existsSync(from) || !fs.statSync(from).isFile()) {
    throw new Error(`the copy '${name}': ${specifier} is not a file`);
  }
  return { from, packageDir };
}
