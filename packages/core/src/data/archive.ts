/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { RuntimeContext } from '../task/index.js';
import { unzip } from '../util/zip/zip.js';

// The bounds of an archive read (`util/_spec/assets.md` §12): what a zip of a format built on core may hold, checked
// before an entry is inflated (EC-91). The central directory is read first, and its names, counts, declared sizes and
// ratios are the bounds' to check; a name is a path under the archive's root, never above it. The format of what the
// archive holds (its index, its spec) is the format's own and calls these.

/** What an archive may hold (EC-91): checked from the central directory before an entry is inflated. */
export interface ArchiveLimits {
  /** Entries (directories included): 1,000. */
  readonly maxEntries: number;
  /** The entries' expanded sizes together: 256 MB. */
  readonly maxBytes: number;
  /** One entry's expanded size: 64 MB, the bound of a file parsed whole. */
  readonly maxEntryBytes: number;
  /** The expanded size over the compressed, of an entry larger than `ratioFloor`: 200 (deflate's own is 1,032). */
  readonly maxRatio: number;
  /** An entry no larger than this is not held to the ratio: 64 KB. */
  readonly ratioFloor: number;
  /** A name's length, in characters: 256. */
  readonly maxNameLength: number;
}

export const DefaultArchiveLimits: ArchiveLimits = {
  maxEntries: 1000,
  maxBytes: 256 * 1024 * 1024,
  maxEntryBytes: 64 * 1024 * 1024,
  maxRatio: 200,
  ratioFloor: 64 * 1024,
  maxNameLength: 256,
};

/** Why an entry's name is no path under the root (EC-91), or undefined when it is one. A trailing `/` is a directory. */
export function checkArchiveName(name: string, limits: ArchiveLimits = DefaultArchiveLimits): string | undefined {
  if (name.length === 0) return 'it is empty';
  if (name.length > limits.maxNameLength) return `it is longer than ${limits.maxNameLength}`;
  if (/[\u0000-\u001f\u007f]/.test(name)) return 'it has a control character';
  if (name.includes('\\')) return 'it has a backslash';
  if (name.startsWith('/')) return 'it is absolute';
  if (/^[A-Za-z]:/.test(name)) return 'it names a drive';
  const segments = (name.endsWith('/') ? name.slice(0, -1) : name).split('/');
  for (const s of segments) {
    if (s === '') return 'it has an empty segment';
    if (s === '..') return 'it goes above the root';
    if (s === '.') return 'it has a `.` segment';
  }
  return undefined;
}

/** A name as two entries are compared: a disk that folds case or normalizes would write one over the other. */
export const foldArchiveName = (name: string) => name.normalize('NFC').toLowerCase();

/** Why an archive is refused: a name (`name`), a bound (`bounds`) or bytes that are no zip (`unreadable`). */
export interface ArchiveRefusal {
  readonly kind: 'name' | 'bounds' | 'unreadable';
  readonly message: string;
}

/** An archive's listing: the declared sizes by entry name. */
export type ArchiveListing = Readonly<Record<string, { size: number; csize: number }>>;

/** The bounds an archive's listing (names and declared sizes) must meet: the first one broken, or undefined. */
export function checkArchiveListing(listing: ArchiveListing, limits: ArchiveLimits): ArchiveRefusal | undefined {
  const folded = new Map<string, string>();
  for (const name of Object.keys(listing)) {
    const why = checkArchiveName(name, limits);
    if (why) return { kind: 'name', message: `The entry ${JSON.stringify(name)} is refused: ${why}` };
    const key = foldArchiveName(name);
    const other = folded.get(key);
    if (other !== undefined)
      return {
        kind: 'name',
        message: `The entries ${JSON.stringify(other)} and ${JSON.stringify(name)} are one name`,
      };
    folded.set(key, name);
    const { size, csize } = listing[name];
    if (size > limits.maxEntryBytes)
      return {
        kind: 'bounds',
        message: `The entry ${JSON.stringify(name)} expands to ${size} bytes, more than ${limits.maxEntryBytes}`,
      };
    if (size > limits.ratioFloor && size > limits.maxRatio * csize)
      return {
        kind: 'bounds',
        message: `The entry ${JSON.stringify(name)} expands ${size} bytes from ${csize}, a ratio over ${limits.maxRatio}`,
      };
  }
  return undefined;
}

/** The end record's count of entries (the zip's own, as core reads it: the last record in the final 64 KB). */
function entryCount(data: Uint8Array): number | undefined {
  const first = Math.max(0, data.length - 22 - 65535);
  for (let i = data.length - 22; i >= first; i--)
    if (data[i] === 0x50 && data[i + 1] === 0x4b && data[i + 2] === 5 && data[i + 3] === 6)
      return data[i + 10] | (data[i + 11] << 8);
  return undefined;
}

/** The bytes as the buffer `unzip` reads (a view over part of a buffer is copied out). */
export function archiveBuffer(bytes: Uint8Array): ArrayBuffer {
  const b = bytes.buffer as ArrayBuffer;
  return bytes.byteOffset === 0 && bytes.byteLength === b.byteLength ? b : (bytes.slice().buffer as ArrayBuffer);
}

/**
 * The listing of an archive within the bounds, or why not: the whole size, the entry count and the declared sizes of
 * the central directory (read before any entry is inflated), two entries of one name, then each name and size.
 */
export async function readArchiveListing(
  runtime: RuntimeContext,
  bytes: Uint8Array,
  limits: ArchiveLimits = DefaultArchiveLimits,
): Promise<{ readonly buffer: ArrayBuffer; readonly listing: ArchiveListing } | { readonly refused: ArchiveRefusal }> {
  if (bytes.byteLength > limits.maxBytes)
    return {
      refused: {
        kind: 'bounds',
        message: `The archive has ${bytes.byteLength} bytes, more than ${limits.maxBytes}`,
      },
    };
  const buffer = archiveBuffer(bytes);
  let listing: ArchiveListing;
  try {
    listing = (await unzip(runtime, buffer, true, {
      maxEntries: limits.maxEntries,
      maxBytes: limits.maxBytes,
    })) as ArchiveListing;
  } catch (e) {
    const message = e instanceof Error ? e.message : String(e);
    return { refused: { kind: /bound/.test(message) ? 'bounds' : 'unreadable', message: `The archive: ${message}` } };
  }
  // the listing is a map by name: two entries of one name show only the last, and each would be inflated
  const declared = entryCount(bytes);
  if (declared !== undefined && declared !== Object.keys(listing).length)
    return { refused: { kind: 'name', message: 'Two entries of the archive have one name' } };
  const refused = checkArchiveListing(listing, limits);
  return refused ? { refused } : { buffer, listing };
}
