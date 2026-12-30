/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files a page reads: named by who wrote it, or found in its code.

import { basename, dirname, isAbsolute, join, relative, resolve } from 'node:path';
import { type DataFile, type DataLayout, dataTable, readTable } from '@molstar/app-export-extension';
import { download, isFolder, posix, readIf, writeInto } from './disk.js';
import { type EntryReader, isEntry, readEntries } from './entries.js';
import { ExitCode, Failure } from './failure.js';

export const isAddress = (text: string) => /^https?:\/\//i.test(text);

/** A file of a page, as its code would write it: `./data/my.cif`. */
export function addressOf(path: string, page: string): string {
  const r = posix(relative(page, path));
  if (r.startsWith('..') || isAbsolute(r))
    throw new Failure(`${path} is not in the page's folder (${page})`, ExitCode.Usage, [
      'A page reads what is beside it or under it: move the file there.',
    ]);
  return `./${r}`;
}

/** Each of `named`: an address, a file (from `from`, by its place from `page`) or an entry's id. */
export async function readNamed(
  named: readonly string[],
  { from, page, entries = readEntries }: { from: string; page: string; entries?: EntryReader },
): Promise<DataFile[]> {
  const files: DataFile[] = [];
  const ids: string[] = [];
  for (const name of new Set(named)) {
    if (isAddress(name)) {
      files.push({ address: name, bytes: (await download(name)).bytes });
      continue;
    }
    const path = resolve(from, name);
    const bytes = await readIf(path);
    if (bytes) files.push({ address: addressOf(path, page), bytes });
    else if (isEntry(name)) ids.push(name);
    else
      throw new Failure(`'${name}' is no file here (${path}), no address and no entry`, ExitCode.Usage, [
        "Write an entry ('1tup', 'AF-P04637-F1'), an address (https://…) or a file.",
      ]);
  }
  return [...files, ...(await entries(ids))];
}

export interface DataStep {
  readonly folder: string;
  readonly named: readonly string[];
  readonly layout: DataLayout;
  readonly entries?: EntryReader;
}

/** The step `data`: the files and their table in `folder`, with what is in it already; the page is beside the folder. */
export async function dataStep({ folder, named, layout, entries }: DataStep) {
  const at = resolve(folder);
  const files = await readNamed(named, { from: process.cwd(), page: dirname(at), ...(entries ? { entries } : {}) });
  const before = (await isFolder(at)) ? await readIf(join(at, 'files.js')) : undefined;
  const known = before && readTable(new TextDecoder().decode(before));
  if (before && !known)
    throw new Failure(`${join(folder, 'files.js')} is not a table of molstar-app: it is left as it is`, ExitCode.Io);
  const made = dataTable(files, layout, known);
  await writeInto(at, new Map(made.files));
  return { files, line: `<script src="${basename(at)}/files.js"></script>` };
}

/** What Mol* and pages read, by the end of its name. */
const DataName =
  /\.(?:cif|mmcif|mcif|bcif|pdb|pdbqt|ent|gro|mmtf|sdf|sd|mol|mol2|xyz|lammpstrj|data|xtc|dcd|trr|nctraj|psf|prmtop|top|ccp4|mrc|map|dsn6|brix|cube|dx|dxbin|ply|obj|mvsj|mvsx|molsj|molsx|molj|molx|json|csv|tsv|txt|fasta|fa|a3m|sto|gff|bed|bw)(?:\.gz)?$/i;

export interface FoundData {
  readonly entries: readonly string[];
  readonly addresses: readonly string[];
  /** As the code writes them. */
  readonly files: readonly string[];
}

/**
 * The entries, addresses and files that code names word for word (its comments taken out before). `isThere`: whether the
 * page has a file. What a script puts together as it runs is not found: `check` tells it.
 */
export async function findData(code: string, isThere: (path: string) => Promise<boolean>): Promise<FoundData> {
  const entries = new Set<string>();
  const addresses = new Set<string>();
  const files = new Set<string>();
  for (const m of code.matchAll(/\b(?:structure\(\s*|entry:\s*)(["'`])([^"'`\\\n]{1,60})\1/g))
    if (isEntry(m[2].trim())) entries.add(m[2].trim());
  for (const m of code.matchAll(/\bids:\s*\[([^\]]{1,2000})\]/g))
    for (const t of m[1].matchAll(/(["'`])([^"'`]+)\1/g)) if (isEntry(t[2])) entries.add(t[2].trim());
  for (const m of code.matchAll(/(["'`])([^"'`\\\n]{3,500})\1/g)) {
    const text = m[2].trim();
    if (text.includes('${')) continue;
    if (isAddress(text)) {
      if (URL.canParse(text) && DataName.test(new URL(text).pathname)) addresses.add(text);
    } else if (/^[\w./@~ -]+\.\w+$/.test(text) && !/\.(?:m?[jt]sx?|css|html?)$/i.test(text) && (await isThere(text)))
      files.add(text);
  }
  return { entries: [...entries], addresses: [...addresses], files: [...files] };
}
