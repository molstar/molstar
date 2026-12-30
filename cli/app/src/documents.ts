/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files a MolViewSpec document reads: its structures and maps, the pictures and sounds of its texts.

import { Task } from '@molstar/core/task';
import { unzip } from '@molstar/core/util/zip/zip';
import type { DataFile } from '@molstar/app-builder-extension';
import type { MVSData } from '@molstar/mvs-builder';
import { documentAddresses } from '@molstar/mvs-builder/addresses';
import { ExitCode, Failure, messageOf } from './failure.js';

/** Stands for the page's folder, as in the page (`PackedBase` of `@molstar/struct-plugin/packed-files`). */
const Page = 'https://packed.invalid/';

/** Whether an address is of a document, by its name. */
export const isDocument = (address: string) => /\.mvs[jx]$/i.test(address.replace(/[?#].*$/, ''));

export interface NamedFile {
  /** As the page reads it: absolute, or from the page (`./data/1.cif`). */
  readonly address: string;
  /** Where it is named, in words: `the text of step "pocket" of ./story.mvsj`. */
  readonly by: string;
}

/** A document's data, and for an `.mvsx` the names of the files in it. */
export async function readDocument({ address, bytes }: Pick<DataFile, 'address' | 'bytes'>) {
  try {
    let text = bytes;
    let inside: ReadonlySet<string> | undefined;
    if (bytes[0] === 0x50 && bytes[1] === 0x4b) {
      const files = (await Task.create('Unzip', (ctx) =>
        unzip(ctx, bytes.slice().buffer as ArrayBuffer),
      ).run()) as Record<string, Uint8Array>;
      text = files['index.mvsj'];
      if (!text) throw new Error('there is no index.mvsj in it');
      inside = new Set(Object.keys(files).map((n) => n.replace(/^(?:\.\/)+/, '')));
    }
    const data = JSON.parse(new TextDecoder().decode(text)) as MVSData;
    const states = data?.kind === 'multiple' ? data.snapshots : [data];
    if (!Array.isArray(states) || !states.length || states.some((s) => !s?.root)) throw new Error('no scene is in it');
    return { data, ...(inside ? { inside } : {}) };
  } catch (e) {
    throw new Failure(`${address} is no MolViewSpec document: ${messageOf(e)}`, ExitCode.Io);
  }
}

/** The files that a document reads, but for those in its own archive. */
export async function namedByDocument(file: Pick<DataFile, 'address' | 'bytes'>): Promise<NamedFile[]> {
  const { data, inside } = await readDocument(file);
  const base = new URL(file.address, Page).href;
  const found = new Map<string, NamedFile>();
  for (const { address, by, step } of documentAddresses(data)) {
    const place = inside && URL.canParse(address, Page) ? decoded(new URL(address, Page).href.slice(Page.length)) : '';
    if (inside?.has(place) || !URL.canParse(address, base)) continue;
    const { href } = new URL(address, base);
    const named = href.startsWith(Page) ? `./${decoded(href.slice(Page.length))}` : href;
    if (found.has(named)) continue;
    const where = step === undefined ? file.address : `step ${JSON.stringify(step)} of ${file.address}`;
    found.set(named, { address: named, by: by === 'node' ? where : `the text of ${where}` });
  }
  return [...found.values()];
}

function decoded(path: string): string {
  try {
    return decodeURIComponent(path);
  } catch {
    return path;
  }
}
