/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files a page reads by address, as a script of its own (`globalThis.molstarPacked`, which
// `@molstar/struct-plugin/packed-files` reads). A plain script, since a page from a disk runs no module and fetches nothing.

import { toBase64 } from '@molstar/core/util/base64';
import { mediaType } from './media-types.js';

/** A packed file as the table has it (`@molstar/struct-plugin/packed-files`, `PackedFile`). */
export type PackedFile =
  | { readonly base64: string; readonly type?: string }
  | { readonly file: string; readonly type?: string };
export type PackedFiles = Readonly<Record<string, PackedFile>>;

/** `file`: the bytes in the script; `modules`: as files beside it, which only a server gives. */
export type DataLayout = 'file' | 'modules';

export interface DataFile {
  /** What the page reads it by: an absolute address, or one relative to the page (`./my.cif`). */
  readonly address: string;
  readonly bytes: Uint8Array;
  readonly type?: string;
}

export interface DataTable {
  /** By name in the folder of the data: `files.js`, and in modules each file. */
  readonly files: ReadonlyMap<string, Uint8Array>;
  readonly table: PackedFiles;
}

const Before = 'globalThis.molstarPacked = Object.assign(globalThis.molstarPacked ?? {}, ';
const Head = '// The files this page has with it, by the address they are read from. Made by molstar-app.\n';

/** A name for the file of `address`, not one of `taken`. */
function nameFor(address: string, taken: ReadonlySet<string>): string {
  const last =
    address
      .replace(/[?#].*$/, '')
      .replace(/\/+$/, '')
      .split('/')
      .pop() ?? '';
  const safe = last.replace(/[^\w.-]+/g, '-').replace(/^[._-]+/, '') || 'file';
  if (!taken.has(safe)) return safe;
  const [, stem, extension] = /^(.*?)((?:\.[^.]*)*)$/.exec(safe)!;
  for (let i = 2; ; i++) if (!taken.has(`${stem}-${i}${extension}`)) return `${stem}-${i}${extension}`;
}

/**
 * `files` with what is in `known` (a table written before) as the script and its files; `reserved`: names in the folder
 * that are somebody's own.
 */
export function dataTable(
  files: readonly DataFile[],
  layout: DataLayout,
  known: PackedFiles = {},
  reserved: Iterable<string> = [],
): DataTable {
  const out = new Map<string, Uint8Array>();
  const table: Record<string, PackedFile> = { ...known };
  const taken = new Set([
    'files.js',
    ...reserved,
    ...Object.values(known).flatMap((f) => ('file' in f ? [f.file] : [])),
  ]);
  for (const { address, bytes, type = mediaType(address) } of files) {
    if (layout === 'file') {
      table[address] = { base64: toBase64(bytes), type };
      continue;
    }
    const before = table[address];
    const name = before && 'file' in before ? before.file : nameFor(address, taken);
    taken.add(name);
    out.set(name, bytes);
    table[address] = { file: name, type };
  }
  // (`<` escaped: the script may be put in a page)
  const json = JSON.stringify(table, undefined, 1).replaceAll('<', '\\u003c');
  // a file is named beside the script, wherever the page is
  const isBeside = Object.values(table).some((f) => 'file' in f);
  const script = isBeside
    ? `${Head}{\nconst at = document.currentScript.src;\nconst table = ${json};\nfor (const f of Object.values(table)) if (f.file) f.file = new URL(f.file, at).href;\n${Before}table);\n}\n`
    : `${Head}${Before}${json});\n`;
  out.set('files.js', new TextEncoder().encode(script));
  return { files: out, table };
}

/** The table of a script that `dataTable` wrote; undefined for any other script. */
export function readTable(script: string): PackedFiles | undefined {
  if (!script.startsWith(Head)) return undefined;
  const from = script.indexOf('{\n ', Head.length);
  const to = script.lastIndexOf('\n}', script.includes('const table = ') ? script.indexOf(';\nfor (') : undefined) + 2;
  try {
    return from < 0 ? {} : (JSON.parse(script.slice(from, to)) as PackedFiles);
  } catch {
    return undefined;
  }
}
