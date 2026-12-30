/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `molstar`'s ready-made files: what a page loads by a script or a module, copied as it is.

import { createRequire } from 'node:module';
import { dirname, join, resolve } from 'node:path';
import type { DataLayout } from '@molstar/app-builder-extension';
import { type Files, filesUnder, readIf } from './disk.js';
import { ExitCode, Failure } from './failure.js';

export const ModuleFile = 'molstar-view.js';
export const ScriptFile = 'molstar-view.global.js';

export interface MolstarFiles {
  readonly version: string;
  /** The names a page can import: `panels` in modules only. */
  readonly names: readonly string[];
  /** By name in the folder they are put in. */
  readonly files: Files;
  /** The modules that a first picture loads, by name as in `files`; none: a page of one script, or an older `molstar`. */
  readonly first: readonly string[];
}

/** `from`: a folder with them; else the `molstar` package's own that this command came with. */
export async function molstarFiles(layout: DataLayout, from?: string): Promise<MolstarFiles> {
  let folder: string;
  if (from) folder = resolve(from);
  else {
    const root = dirname(createRequire(import.meta.url).resolve('molstar/package.json'));
    folder = join(root, 'build/view');
  }
  const module = await readIf(join(folder, ModuleFile));
  const script = await readIf(join(folder, ScriptFile));
  if (!module || !script)
    throw new Failure(`${folder} has no ${ModuleFile} and ${ScriptFile}`, ExitCode.Io, [
      from ? '--molstar names the folder build/view of the npm package `molstar`.' : 'Install `molstar` again.',
    ]);
  const text = new TextDecoder().decode(module);
  const version = /^\/\/ Mol\* (\S+?)\.? /m.exec(text)?.[1] ?? 'unknown';
  const said = /export\s*\{([^}]*)\}\s*(?:from\s*["'][^"']*["'])?;?\s*$/.exec(text)?.[1] ?? '';
  const names = said
    .split(',')
    .map(
      (n) =>
        n
          .trim()
          .split(/\s+as\s+/)
          .pop()!,
    )
    .filter((n) => /^[\w$]+$/.test(n));
  const files: Files = new Map();
  if (layout === 'file') files.set(ScriptFile, script);
  else
    for (const [name, bytes] of await filesUnder(folder))
      if (name === ModuleFile || name.startsWith('chunks/')) files.set(name, bytes);
  const licence = (await readIf(join(folder, '../../LICENSE'))) ?? (await readIf(join(folder, 'LICENSE')));
  if (licence) files.set('LICENSE', licence);
  const others = await readIf(join(folder, 'THIRD-PARTY-LICENSES.txt'));
  if (others) files.set('THIRD-PARTY-LICENSES.txt', others);
  const list = layout === 'modules' ? await readIf(join(folder, 'first-picture.json')) : undefined;
  const first = list ? (JSON.parse(new TextDecoder().decode(list)) as string[]).filter((name) => files.has(name)) : [];
  return { version, first, names: layout === 'file' ? names.filter((n) => n !== 'panels') : names, files };
}

/** An address of `molstar`'s own page files, on any host: its version where it says one. */
export function molstarAddress(address: string): { version?: string; file: string } | undefined {
  // (beside the page, where the step `runtime` put it)
  const own = /^(?![a-z]+:|\/\/)(?:.*\/)?(molstar-view(?:\.global)?\.js)$/.exec(address);
  if (own) return { file: own[1] };
  const m = /(?:^|\/)molstar(?:@([\w.^~-]+))?(?:\/build\/view\/(molstar-view(?:\.global)?\.js))?(?:[?#].*)?$/.exec(
    address,
  );
  if (!m || (!m[2] && !/^https?:/.test(address))) return undefined;
  return { ...(m[1] ? { version: m[1] } : {}), file: m[2] ?? ScriptFile };
}
