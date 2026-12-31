/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.bittrich@rcsb.org>
 * @author SuhrudhC <152193534+SuhrudhC@users.noreply.github.com>
 */

import type { Structure } from '@molstar/model/model/structure';
import type { Vec3 } from '@molstar/core/math/linear-algebra';

export interface ShrakeRupleyContext {
  structure: Structure;
  spherePoints: Vec3[];
  probeSize: number;
  nonPolymer: boolean;
  traceOnly: boolean;
  scalingConstant: number;
  maxLookupRadius: number;
  atomRadiusType: Int8Array;
  serialResidueIndex: Int32Array;
  /** Accessible surface area values */
  area: Float32Array;
}

/** Chothia's amino acid and nucleotide atom vdw radii */
export const VdWLookup = [
  -1.0, // 0: missing
  1.76, // 1: trigonal C
  1.87, // 2: tetrahedral C
  1.65, // 3: trigonal N
  1.5, // 4: tetrahedral N
  1.4, // 5: O
  1.85, // 6: S
  1.8, // 7: C (nucleic)
  1.6, // 8: N (nucleic)
  1.4, // 9: P (nucleic)
]; // can still be appended on-the-fly for rare elements like selenium

export { DefaultMaxAsa, MaxAsa } from '@molstar/model/model/structure/model/types';
