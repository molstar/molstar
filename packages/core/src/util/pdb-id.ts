/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The PDB's entry ids: 4 characters (`1cbs`), or wwPDB's extended form, `pdb_` and 8 (`pdb_00001cbs`), the only one new
// entries will have (`pdb_1000axyz`).

/** What a PDB id is, for a hint. */
export const PdbIdHint = 'PDB ids are 4 characters (1cbs) or extended: pdb_ and 8 (pdb_00001cbs).';

/**
 * An id as every server of the PDB answers it: the extended form of a 4-character id (`pdb_00001cbs`) is the same entry
 * as its last four, given back as those, since some servers know only them. Anything else as it is, and its case kept.
 */
export function shortPdbId(id: string): string {
  return /^pdb_0000([1-9][a-z0-9]{3})$/i.exec(id)?.[1] ?? id;
}

/** The PDB id `text` is, lower case and short where it can be (`shortPdbId`), or undefined. */
export function pdbId(text: string): string | undefined {
  const id = shortPdbId(text).toLowerCase();
  return /^(?:[1-9][a-z0-9]{3}|pdb_(?!0000)[a-z0-9]{8})$/.test(id) ? id : undefined;
}
