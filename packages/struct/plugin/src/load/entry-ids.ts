/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Entry ids as the databases' addresses take them (plugin › Loading › Entries), and which database's a text is.

import { pdbId } from '@molstar/core/util/pdb-id';

/** A PDB id in both forms, else a PDB-IHM `PDBDEV_` id padded to eight digits (v5's). */
export function pdbIhmId(id: string): string {
  const pdb = pdbId(id);
  if (pdb) return pdb;
  const upper = id.toUpperCase();
  return upper.startsWith('PDBDEV_') ? upper : `PDBDEV_${upper.padStart(8, '0')}`;
}

/** A PDB-IHM download's name, v5's: `PDB-IHM: <PDB id>` (as written, upper case), else the `PDBDEV_` id. */
export function pdbIhmLabel(id: string): string {
  return pdbId(id) ? `PDB-IHM: ${id.toUpperCase()}` : pdbIhmId(id);
}

/** An AlphaFold DB id without its version (`-v6`, a file's `-model_v6`): not part of it, though the pages show it. */
export function afdbId(id: string): string {
  return id.replace(/-(?:model_)?v\d+$/i, '').toUpperCase();
}

/** `AF-P04637-F1`, an isoform's `AF-P04637-2-F1`, or a numbered model's `AF-0000000066074510`. */
const AfdbEntry = /^AF-(?:[A-Z0-9]{6,10}(?:-\d+)?-F\d+|\d{16})$/;

/** UniProt's own pattern of an accession, an isoform's number after it. */
const Accession = /^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$/;

/** The UniProt accession a text is (`P04637`, an isoform's `P04637-2`), upper case; else undefined. */
export function accessionOf(text: string): string | undefined {
  const id = text.trim().toUpperCase();
  return Accession.test(id) ? id : undefined;
}

/**
 * The entry a text names by its form alone: a PDB id (either form), a PDB-IHM one or an AlphaFold DB one, with the source
 * `data.load-entry` reads it from; else undefined. A bare UniProt accession (`P04637`) is a protein, not a structure:
 * undefined.
 */
export function entryOf(
  text: string,
): { readonly source: 'pdb' | 'pdb-ihm' | 'afdb'; readonly id: string } | undefined {
  const t = text.trim();
  const pdb = pdbId(t);
  if (pdb) return { source: 'pdb', id: pdb };
  if (/^PDBDEV_\d{8}$/i.test(t)) return { source: 'pdb-ihm', id: t.toUpperCase() };
  const af = afdbId(t);
  return AfdbEntry.test(af) ? { source: 'afdb', id: af } : undefined;
}

/** A source's reader of its own ids (`EntrySourceConfig.reads`): what `entryOf` says is that source's. */
export const readsEntry = (source: 'pdb' | 'pdb-ihm' | 'afdb') => (text: string) => {
  const entry = entryOf(text);
  return entry?.source === source ? entry.id : undefined;
};

/** AlphaFold DB's reader: its own ids, and the protein's UniProt accession, which it answers with its prediction. */
export const readsAfdb = (text: string) => readsEntry('afdb')(text) ?? accessionOf(text);
