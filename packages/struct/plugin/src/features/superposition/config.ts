/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `config.superposition` (plugin › Tools › Superposition): what a method needs and when two results are the same.

export interface SuperpositionConfig {
  superposition: {
    /** 3: fewest atoms that fix an orientation; with fewer the rotation is not determined. */
    minAtoms: number;
    /** 1e-4: transforms equal within this (Å for the translation) are the same: running again is "already so". */
    sameWithin: number;
  };
}

export function SuperpositionConfigDefaults(): SuperpositionConfig {
  return { superposition: { minAtoms: 3, sameWithin: 1e-4 } };
}
