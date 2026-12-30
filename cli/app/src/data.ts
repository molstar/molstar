/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files a page reads: named by who wrote it, or found in its code.

import { readdir } from 'node:fs/promises';
import { basename, dirname, isAbsolute, join, posix as posixPath, relative, resolve } from 'node:path';
import { type DataFile, type DataLayout, dataTable, type MolstarSize, readTable } from '@molstar/app-builder-extension';
import { MVSData } from '@molstar/mvs-builder';
import { isDocument, isSession, type NamedFile, namedByDocument, readDocument, readSession } from './documents.js';
import { download, isFolder, isIn, posix, readIf, writeInto } from './disk.js';
import { type EntryReader, isEntry, readEntries } from './entries.js';
import { ExitCode, Failure, messageOf } from './failure.js';
import { literalsOf } from './literals.js';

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

/** A file that a document names and that cannot be had. */
export interface MissedFile {
  readonly address: string;
  readonly why: string;
}

/**
 * The files that the documents and sessions among `files` read, each once, but for those that are there: read by `local` (`./my.cif`,
 * from the page) or from the network. One that cannot be read is told, not thrown: all of them are known at once.
 */
export async function filesOfDocuments(
  files: readonly DataFile[],
  local: (address: string) => Promise<Uint8Array | undefined>,
): Promise<{
  files: (DataFile & { readonly by: string })[];
  missed: MissedFile[];
  issues: string[];
  size: MolstarSize;
}> {
  const known = new Set(files.map((f) => f.address));
  const named = new Map<string, string>();
  const missed: MissedFile[] = [];
  let size: MolstarSize = 'light';
  /** What is wrong with a document, which no page would show. */
  const issues: string[] = [];
  const add = (more: readonly NamedFile[]) => {
    for (const { address, by } of more) if (!known.has(address) && !named.has(address)) named.set(address, by);
  };
  for (const file of files) {
    try {
      if (isSession(file.address)) {
        const session = await readSession(file);
        add(session.files);
        if (session.size === 'full') size = 'full';
        for (const server of session.servers)
          issues.push(`${file.address} reads a map in parts from ${server}: that is drawn only with a network`);
      }
      if (!isDocument(file.address)) continue;
      const document = await readDocument(file);
      const wrong = MVSData.validationIssues(document.data)?.map((i) => i.trim()) ?? [];
      if (wrong.length)
        issues.push(`${file.address} is not right, so nothing of it is shown: ${wrong.slice(0, 4).join(' ')}`);
      add(namedByDocument(file, document));
    } catch (e) {
      missed.push({ address: file.address, why: messageOf(e) });
    }
  }
  const read = await Promise.all(
    [...named].map(async ([address, by]) => {
      try {
        const bytes = isAddress(address) ? (await download(address)).bytes : await local(address);
        if (bytes) return { address, bytes, by };
        missed.push({ address, why: `${address}, named by ${by}, is not there` });
      } catch (e) {
        missed.push({ address, why: `${messageOf(e)} (named by ${by})` });
      }
      return undefined;
    }),
  );
  // (they come as their reads end: the same words each time)
  missed.sort((a, b) => (a.address < b.address ? -1 : 1));
  return { files: read.filter((f) => f !== undefined), missed, issues, size };
}

export interface DataStep {
  readonly folder: string;
  readonly named: readonly string[];
  readonly layout: DataLayout;
  /** What cannot be read of the files that a document names is left out, told. */
  readonly allowNetwork?: boolean;
  readonly entries?: EntryReader;
}

/** The step `data`: the files and their table in `folder`, with what is in it already; the page is beside the folder. */
export async function dataStep({ folder, named, layout, allowNetwork, entries }: DataStep) {
  const at = resolve(folder);
  const page = dirname(at);
  const given = await readNamed(named, { from: process.cwd(), page, ...(entries ? { entries } : {}) });
  const {
    files: more,
    missed,
    issues,
  } = await filesOfDocuments(given, async (address) => {
    const path = resolve(page, address);
    return isIn(page, path) ? readIf(path) : undefined;
  });
  if (missed.length && !allowNetwork)
    throw new Failure(
      `What a document names cannot be read:\n  ${missed.map((m) => m.why).join('\n  ')}`,
      ExitCode.Io,
      ['Correct it in the document, or give --allow-network to go on without.'],
    );
  const files: DataFile[] = [...given, ...more.map(({ address, bytes }) => ({ address, bytes }))];
  const before = (await isFolder(at)) ? await readIf(join(at, 'files.js')) : undefined;
  const known = before && readTable(new TextDecoder().decode(before));
  if (before && !known)
    throw new Failure(`${join(folder, 'files.js')} is not a table of molstar-app: it is left as it is`, ExitCode.Io);
  // (what else is in the folder is the page's own)
  const own = (await isFolder(at)) ? await readdir(at) : [];
  const ours = new Set(Object.values(known ?? {}).flatMap((f) => ('file' in f ? [f.file] : [])));
  const made = dataTable(
    files,
    layout,
    known,
    own.filter((n) => !ours.has(n)),
  );
  await writeInto(at, new Map(made.files));
  return { files, missed, issues, line: `<script src="${basename(at)}/files.js"></script>` };
}

/** What Mol* and pages read, by the end of its name. */
const DataName =
  /\.(?:cif|mmcif|mcif|bcif|pdb|pdbqt|ent|gro|mmtf|sdf|sd|mol|mol2|xyz|lammpstrj|data|xtc|dcd|trr|nctraj|psf|prmtop|top|ccp4|mrc|map|dsn6|brix|cube|dx|dxbin|ply|obj|mvsj|mvsx|molsj|molsx|molj|molx|json|csv|tsv|txt|fasta|fa|a3m|sto|gff|bed|bw)(?:\.gz)?$/i;

/** What a page shows or plays: a tag reads it, not a script. */
const AssetName = /\.(?:png|jpe?g|gif|webp|avif|svg|ico|woff2?|ttf|otf|eot|mp3|wav|ogg|mp4|webm)$/i;
const bare = (address: string) => address.replace(/[?#].*$/, '');

export const isAsset = (address: string) => AssetName.test(bare(address));

export interface FoundData {
  readonly entries: readonly string[];
  /** Numbers in the place of an entry (`entry: '2024'`): perhaps something else. */
  readonly perhaps: readonly string[];
  /** What looks like an entry in a build's code, where `structure` has another name. */
  readonly guessed: readonly string[];
  readonly addresses: readonly string[];
  /** As the page reads them. */
  readonly files: readonly string[];
  /** Pictures and the like on the network, which only a tag of the page or its own folder brings. */
  readonly outside: readonly string[];
}

/** An address that a script in `folder` (from the page) reads from its own place: `new URL('./a.json', import.meta.url)`. */
export function besideScript(code: string, start: number, end: number): boolean {
  return (
    /\bnew\s+URL\(\s*$/.test(code.slice(Math.max(0, start - 40), start)) &&
    /^\s*,\s*import\.meta\.url/.test(code.slice(end, end + 60))
  );
}

/** A size or a time in a style (`30px`), which has the form of an entry. */
const Measure = /^\d+(?:px|r?em|v[hw]|ms|deg|fr|pt|ch)$/i;

/** What a build calls `structure` where it leaves Mol* outside: `import{structure as n}from"https://…"`. */
const renamed = (code: string) =>
  [...code.matchAll(/\bimport\s*(?:[\w$]+\s*,\s*)?\{([^{}]*)\}\s*from\b/g)].flatMap(
    ([, names]) => /(?:^|,)\s*structure\s+as\s+([\w$]+)/.exec(names)?.[1] ?? [],
  );

/** Whether a build put Mol* itself into this code. */
export const hasMolstar = (code: string) => code.includes('structure-representation-3d');

/**
 * The entries, addresses and files that code names word for word (its comments taken out before). `isThere`: whether the
 * page has a file; `folder`: the code's own, from the page. What a script puts together as it runs is not found: `check`
 * tells it. `own`, in a build's code with Mol* in it: the strings of Mol* itself, which are not the page's.
 */
export async function findData(
  code: string,
  isThere: (path: string) => Promise<boolean>,
  folder = '',
  own?: ReadonlySet<string>,
): Promise<FoundData> {
  const guessed = new Set<string>();
  const entries = new Set<string>();
  const perhaps = new Set<string>();
  const addresses = new Set<string>();
  const files = new Set<string>();
  const outside = new Set<string>();
  const calls = renamed(code).map((name) => `${name}(`);
  /** The end of the last of `ids: ['1cbs', …`. */
  let list = -1;
  for (const { text: said, start, end } of literalsOf(code)) {
    const text = said.trim();
    if (own?.has(said)) continue;
    if (own && isEntry(text) && /[a-z]/i.test(text) && !Measure.test(text)) guessed.add(text);
    const before = code.slice(Math.max(0, start - 60), start);
    // (a short name may be another thing's too, deeper in: so a guess)
    const call = before.trimEnd();
    const isCalled = calls.some((c) => call.endsWith(c) && !/[\w$.]/.test(call.at(-c.length - 1) ?? ''));
    if (isCalled && isEntry(text) && !Measure.test(text)) guessed.add(text);
    const isListed = /\bids["']?\s*:\s*\[\s*$/.test(before) || (list >= 0 && /^\s*,\s*$/.test(code.slice(list, start)));
    list = isListed ? end : -1;
    const isNamed = /\bstructure\(\s*$/.test(before);
    if (isNamed || isListed || /\bentry["']?\s*[:=]\s*$/.test(before)) {
      if (isEntry(text)) (isNamed || /\D/.test(text) ? entries : perhaps).add(text);
    }
    // (`{id}`: a pattern, not an address)
    if (text.length < 3 || text.length > 500 || /[\n{}<>]/.test(text)) continue;
    if (isAddress(text)) {
      if (!URL.canParse(text)) continue;
      if (DataName.test(new URL(text).pathname)) addresses.add(text);
      else if (isAsset(text)) outside.add(text);
    } else if (/\.\w+$/.test(bare(text)) && !/\.(?:m?[jt]sx?|css|html?)$/i.test(bare(text)) && !isAsset(text)) {
      const path = folder && besideScript(code, start, end) ? posixPath.join(folder, text) : text;
      if (await isThere(path)) files.add(path);
    }
  }
  return {
    entries: [...entries],
    perhaps: [...perhaps],
    guessed: [...guessed].filter((id) => !entries.has(id)),
    addresses: [...addresses],
    files: [...files],
    outside: [...outside],
  };
}
