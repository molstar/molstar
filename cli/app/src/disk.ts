/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files of a step: read once, written whole or not at all, over nothing that is not a package of ours.

import { createHash, randomBytes } from 'node:crypto';
import { existsSync } from 'node:fs';
import { lstat, mkdir, readdir, readFile, realpath, rename, rm, rmdir, stat, writeFile } from 'node:fs/promises';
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

const NoFile = ['ENOENT', 'EISDIR', 'ENOTDIR', 'ENAMETOOLONG', 'EINVAL', 'ELOOP', 'ERR_INVALID_ARG_VALUE'];

export async function readIf(path: string): Promise<Uint8Array | undefined> {
  try {
    return new Uint8Array(await readFile(path));
  } catch (e) {
    // (any text of a script may be asked for: too long for a name, or none that a disk can have)
    if (NoFile.includes((e as NodeJS.ErrnoException).code ?? '')) return undefined;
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

/** A name that stays in its folder. */
function placeOf(folder: string, name: string): string {
  const path = join(folder, name);
  if (isAbsolute(name) || !isIn(folder, path))
    throw new Failure(`'${name}' is outside ${folder}: nothing is written there`);
  return path;
}

/** Adds files to a folder, over those of the same names. */
export async function writeInto(folder: string, files: Files) {
  const places = [...files].map(([name, bytes]) => [placeOf(folder, name), bytes] as const);
  for (const [path, bytes] of places) {
    await mkdir(dirname(path), { recursive: true });
    await writeFile(path, bytes);
  }
}

/** Where a path is once links are followed; what is not there yet, by the folder it would be in. */
export async function realOf(path: string): Promise<string> {
  const at = resolve(path);
  return realpath(at).catch(async () => (dirname(at) === at ? at : join(await realOf(dirname(at)), basename(at))));
}

const hashOf = (bytes: Uint8Array) => createHash('sha256').update(bytes).digest('hex').slice(0, 16);

/** The file that says which files of a package are ours. */
export const markOf = (files: Files, about: object): Uint8Array =>
  new TextEncoder().encode(
    `${JSON.stringify({ madeBy: 'molstar-app pack', ...about, files: Object.fromEntries([...files].map(([n, b]) => [n, hashOf(b)])) }, undefined, 1)}\n`,
  );

async function madeBefore(folder: string): Promise<Record<string, string> | undefined> {
  const mark = await readIf(join(folder, Mark));
  try {
    const { files } = JSON.parse(new TextDecoder().decode(mark)) as { files?: Record<string, string> };
    return typeof files === 'object' && files ? files : undefined;
  } catch {
    return undefined;
  }
}

/** What a folder may have before a package is put in it: a web host's own. */
const OfHost = /^(?:\.git|\.DS_Store|CNAME)$/;

/**
 * Writes `files` (their `Mark` among them) as the folder `out`: new, empty, or a package made before, whose files they
 * replace. What we did not make, or somebody changed since, is never written over nor removed.
 */
export async function writeFolder(out: string, files: Files) {
  const at = resolve(out);
  let before: Record<string, string> = {};
  if (existsSync(at)) {
    if (!(await isFolder(at))) throw new Failure(`${out} is a file, not a folder`, ExitCode.Io);
    const made = await madeBefore(at);
    if (!made && (await readdir(at)).some((n) => !OfHost.test(n)))
      throw new Failure(`${out} has files that molstar-app did not make: nothing is written`, ExitCode.Io, [
        'Give -o a new folder.',
      ]);
    before = made ?? {};
    const theirs: string[] = [];
    for (const [name, hash] of Object.entries(before)) {
      const bytes = await readIf(placeOf(at, name));
      if (bytes && hashOf(bytes) !== hash) theirs.push(name);
    }
    const isOurs = (name: string) => name === Mark || Object.hasOwn(before, name);
    for (const [name, bytes] of files) {
      const there = isOurs(name) ? undefined : await readIf(placeOf(at, name));
      if (there && hashOf(there) !== hashOf(bytes)) theirs.push(name);
      // (a link in the folder may lead out of it; a file may be where a folder has to be)
      for (let up = posix(dirname(name)); up !== '.'; up = posix(dirname(up))) {
        const info = await lstat(join(at, up)).catch(() => undefined);
        if (info && !info.isDirectory() && !isOurs(up)) theirs.push(up);
      }
    }
    if (theirs.length)
      throw new Failure(
        `${out} has files that were changed or put there by somebody: nothing is written\n  ${[...new Set(theirs)].slice(0, 8).join('\n  ')}`,
        ExitCode.Io,
        ['Give -o a new folder, or move those files away.'],
      );
  }
  const parent = dirname(at);
  await mkdir(parent, { recursive: true });
  const temporary = join(parent, `.${basename(at)}-${randomBytes(4).toString('hex')}`);
  try {
    await writeInto(temporary, files);
    for (const name of Object.keys(before)) {
      await rm(placeOf(at, name), { force: true });
      // (a folder with nothing left in it)
      for (let up = dirname(name); up !== '.'; up = dirname(up))
        if (
          !(await rmdir(join(at, up)).then(
            () => true,
            () => false,
          ))
        )
          break;
    }
    for (const name of files.keys()) {
      await mkdir(dirname(join(at, name)), { recursive: true });
      await rename(join(temporary, name), join(at, name));
    }
  } finally {
    await rm(temporary, { recursive: true, force: true });
  }
}

const PageMark = '<!-- Made by molstar-app -->';

/** Writes a page of one file: over one that we made, never over a page of somebody's own. */
export async function writePage(out: string, html: string) {
  const there = await readIf(out);
  if (there && !new TextDecoder().decode(there).includes(PageMark))
    throw new Failure(`${out} is a page that molstar-app did not make: nothing is written`, ExitCode.Usage, [
      'Give -o a new name.',
    ]);
  await writeOne(out, `${html.trimEnd()}\n${PageMark}\n`);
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

/** What a folder has that is not for others: settings and keys, and what is installed. */
export const isPrivate = (name: string) =>
  (name.startsWith('.') && name !== '.nojekyll' && name !== '.well-known') ||
  name === 'node_modules' ||
  /^id_(?:rsa|dsa|ecdsa|ed25519)|\.(?:pem|key|p12|pfx|jks|keystore|kdbx)$/i.test(name);

/** Every file under a folder; what is `skip`ped is not gone into, nor is a link to another folder. */
export async function filesUnder(
  folder: string,
  skip: (name: string, path: string) => boolean = () => false,
): Promise<Files> {
  const files: Files = new Map();
  const visit = async (at: string, before: string): Promise<void> => {
    for (const entry of await readdir(at, { withFileTypes: true })) {
      const path = join(at, entry.name);
      if (skip(entry.name, path)) continue;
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
