/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SB NCBR's Struct* shapes (the package's `_spec`): ids, the commands' args and results, what the stub reads of a
// structure; no engine code (the stub and the viewer part import this module only).

import type { Ref } from '@molstar/struct-plugin';

export const SbNcbrId = 'sb-ncbr';
export const ChargeThemeName = 'sb-ncbr-partial-charges';
export const ChargeLabelId = 'sb-ncbr.charge';

export const SbNcbrCommandIds = {
  chargeSets: 'sb-ncbr.charge-sets',
  setChargeSet: 'sb-ncbr.set-charge-set',
} as const;

/** The mmCIF categories of the partial charges: a file carrying them has charges (v5's `hasPartialChargesCategories`). */
export const ChargeCategories = ['atom_site', 'sb_ncbr_partial_atomic_charges', 'sb_ncbr_partial_atomic_charges_meta'];

/** Whether a model's file carries partial charges (its mmCIF categories, read cheaply: no engine code). */
export function carriesCharges(categories: readonly string[]): boolean {
  return ChargeCategories.every((c) => categories.includes(c));
}

export interface StructureArgs {
  readonly structure: Ref;
}

/** `sb-ncbr.set-charge-set`: the charge set the theme and the hover line read (v5's property param `typeId`). */
export interface SetChargeSetArgs {
  readonly structure: Ref;
  /** A set's id, as `charge-sets` lists them (the file's `sb_ncbr_partial_atomic_charges_meta.id`). */
  readonly set: number;
}

/** One charge set of a file, and whether it is the one read. */
export interface ChargeSet {
  readonly id: number;
  /** The method, as the file names it ("SQE+qp/Schindler 2021 (CCD_gen)"). */
  readonly method: string;
  readonly current: boolean;
}
