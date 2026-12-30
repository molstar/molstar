/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files of a step: read once, written whole or not at all, over nothing that is not a package of ours.

import { randomBytes } from 'node:crypto';
import { existsSync } from 'node:fs';
import { mkdir, readdir, readFile, rename, rm, stat, writeFile } from 'node:fs/promises';
import { basename, dirname, isAbsolute, join, relative, resolve, sep } from 'node:path';
import { gzipSync } from 'node:zlib';
import { ExitCode, Failure, messageOf } from './failure.js';

export type Files = Map<string, Uint8Array>;

/** Says that a folder is a package that `pack` made, and may be written over. */
export const Mark = 'molstar-app.json';

export const isIn = (folder: string, path: string) => {
  const r = relative(folder, path);
  return r === '' || (r !== '..' && !r.startsWith(`..${sep}`) && !isAbsolute(r));
};
export const posix = (path: string) => path.split(sep).join('/');

export async function readIf(path: string): Promise<Uint8Array | undefined> {
  try {
    return new Uint8Array(await readFile(path));
  } catch (e) {
    if (['ENOENT', 'EISDIR', 'ENOTDIR'].includes((e as NodeJS.ErrnoException).code ?? '')) return undefined;
    throw new Failure(`${path} cannot be read: ${messageOf(e)}`, ExitCode.Io);
  }
}

export const isFolder = async (path: string) => (await stat(path).catch(() => undefined))?.isDirectory() ?? false;

/** Who asks: AlphaFold DB, for one, refuses Node's own nameless client. */
const Client = { 'User-Agent': 'molstar-app (+https://molstar.org)' };

/** An address read by us, not by the page. */
export async function download(address: string): Promise<{ bytes: Uint8Array; type: string; url: string }> {
  try {
    const response = await fetch(address, { headers: Client, signal: AbortSignal.timeout(120_000) });
    if (!response.ok) throw new Error(`the server answered ${response.status}`);
    const type = (response.headers.get('content-type') ?? '').split(';')[0].trim();
    return { bytes: new Uint8Array(await response.arrayBuffer()), type, url: response.url || address };
  } catch (e) {
    const cause = (e as { cause?: unknown }).cause;
    throw new Failure(`${address} cannot be read: ${messageOf(cause ?? e)}`, ExitCode.Io);
  }
}

/** Adds files to a folder, over those of the same names. */
export async function writeInto(folder: string, files: Files) {
  for (const [name, bytes] of files) {
    const path = join(folder, name);
    await mkdir(dirname(path), { recursive: true });
    await writeFile(path, bytes);
  }
}

/** Writes `files` as the folder `out`: new, empty, or a package made before, which they replace. */
export async function writeFolder(out: string, files: Files) {
  if (existsSync(out)) {
    if (!(await isFolder(out))) throw new Failure(`${out} is a file, not a folder`, ExitCode.Io);
    const there = await readdir(out);
    if (there.length && !there.includes(Mark))
      throw new Failure(`${out} has files that molstar-app did not make: nothing is written`, ExitCode.Io, [
        'Give -o a new folder.',
      ]);
  }
  const parent = dirname(resolve(out));
  await mkdir(parent, { recursive: true });
  const temporary = join(parent, `.${basename(out)}-${randomBytes(4).toString('hex')}`);
  try {
    await writeInto(temporary, files);
    await rm(out, { recursive: true, force: true });
    await rename(temporary, out);
  } finally {
    await rm(temporary, { recursive: true, force: true });
  }
}

export async function writeOne(out: string, bytes: Uint8Array | string) {
  const parent = dirname(resolve(out));
  await mkdir(parent, { recursive: true });
  const temporary = join(parent, `.${basename(out)}-${randomBytes(4).toString('hex')}`);
  try {
    await writeFile(temporary, bytes);
    await rename(temporary, out);
  } finally {
    await rm(temporary, { force: true });
  }
}

/** Every file under a folder; a `skip`ped name is not gone into, nor is a link to another folder. */
export async function filesUnder(folder: string, skip: (name: string) => boolean = () => false): Promise<Files> {
  const files: Files = new Map();
  const visit = async (at: string, before: string): Promise<void> => {
    for (const entry of await readdir(at, { withFileTypes: true })) {
      if (skip(entry.name)) continue;
      const path = join(at, entry.name);
      if (entry.isDirectory()) await visit(path, `${before}${entry.name}/`);
      else if (entry.isFile()) files.set(before + entry.name, new Uint8Array(await readFile(path)));
    }
  };
  await visit(folder, '');
  return files;
}

/** `1.2 MB`, `340 kB`. */
export const sizeWord = (bytes: number) =>
  bytes >= 1e6 ? `${(bytes / 1e6).toFixed(1)} MB` : `${Math.max(1, Math.round(bytes / 1000))} kB`;
export const gzipSize = (bytes: Uint8Array) => gzipSync(bytes).length;
