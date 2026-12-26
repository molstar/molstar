/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The names a place as data may have (plugin › Targets › Places). Apart: read as a module starts, and `place.ts` is in a
// cycle with the reader.

export const PlaceFields = [
  'chain',
  'residue',
  'residues',
  'insertion',
  'name',
  'atom',
  'alt',
  'copy',
  'structure',
] as const;
export const ComponentFields = [
  'label_entity_id',
  'label_asym_id',
  'auth_asym_id',
  'label_seq_id',
  'auth_seq_id',
  'pdbx_PDB_ins_code',
  'beg_label_seq_id',
  'end_label_seq_id',
  'beg_auth_seq_id',
  'end_auth_seq_id',
  'label_comp_id',
  'auth_comp_id',
  'label_atom_id',
  'auth_atom_id',
  'type_symbol',
  'atom_id',
  'instance_id',
] as const;

/** Every name a place may have. */
export const PlaceKeys: readonly string[] = [...PlaceFields, ...ComponentFields];
