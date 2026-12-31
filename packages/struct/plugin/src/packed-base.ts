/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The table of a page's packed files, with nothing to read them by: small enough for what a page starts with
// (`packed-files.ts` reads them).

/** A packed file: its bytes in the page, or the file beside the page that has them. */
export type PackedFile =
  | { readonly base64: string; readonly type?: string }
  | { readonly file: string; readonly type?: string };

/** By address: an absolute one, or relative to the page as its code writes it (`./my.cif`). */
export type PackedFiles = Readonly<Record<string, PackedFile>>;

/** What stands for the folder of a page opened from a disk, which has no address of a server: never a real host. */
export const PackedBase = 'https://packed.invalid/';

/** The table the page has, if it has one. */
export function pagePackedFiles(): PackedFiles | undefined {
  const table = (globalThis as { molstarPacked?: unknown }).molstarPacked;
  return typeof table === 'object' && table !== null ? (table as PackedFiles) : undefined;
}
