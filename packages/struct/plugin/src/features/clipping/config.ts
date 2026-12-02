/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `config.clipping` (plugin › Tools › Clipping): how a cut is placed and told from another. Every number is an item.

export interface ClippingConfig {
  clipping: {
    /** 'pixel': what a cut written makes its representations cut by (or 'instance'). */
    variant: 'pixel' | 'instance';
    placement: {
      /** 12 Å: the least radius a new cut is sized from (a few atoms' bounds would make it too small to see). */
      minRadius: number;
      /** 4 Å: the room a closed shape leaves around a small target. */
      room: number;
      /** 0.5: a closed shape on a target under this part of what is drawn is centered on it (else a window toward the camera). */
      smallFraction: number;
      /** 25 degrees: a new cone's half angle. */
      coneAngle: number;
      /** [0, 0, 1]: the direction toward the viewer when no camera is attached. */
      direction: readonly [number, number, number];
      /** 12 Å: a slab's depth through a large target or everything (a small target's: it and its room). */
      slab: number;
      /** 6 Å: how far past the target a cut kept around it reaches (a ligand's pocket). */
      around: number;
    };
    /** 0.5 Å: positions and sizes within it (and directions within ~2.5 degrees) are the same cut ("the same cut again"). */
    sameWithin: number;
    /**
     * 300 atoms: a view keeps a selection whole against a new cut by default up to this size (a ligand, a few
     * residues); a larger one (a chain) would leave the cut nothing to cut.
     */
    keepWholeMaxAtoms: number;
  };
}

export function ClippingConfigDefaults(): ClippingConfig {
  return {
    clipping: {
      variant: 'pixel',
      placement: {
        minRadius: 12,
        room: 4,
        smallFraction: 0.5,
        coneAngle: 25,
        direction: [0, 0, 1],
        slab: 12,
        around: 6,
      },
      sameWithin: 0.5,
      keepWholeMaxAtoms: 300,
    },
  };
}
