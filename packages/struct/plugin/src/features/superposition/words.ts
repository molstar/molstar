/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// How well a structure lies on another, in the one way every surface says it (plugin › Tools › Superposition).

import type { SuperposedInfo } from './index.js';

/** "RMSD 0.42 Å over 193 of 196, 0.97 Å over all"; every pair within 2 Å: "RMSD 0.42 Å over 194". */
export function rmsdWords({
  rmsd,
  paired,
  pruned,
}: Pick<SuperposedInfo, 'paired' | 'pruned'> & {
  readonly rmsd: number;
}): string {
  const of = (v: number) => `${v.toFixed(2)} Å`;
  if (paired === undefined) return `RMSD ${of(rmsd)}`;
  if (!pruned || pruned.paired === paired) return `RMSD ${of(rmsd)} over ${paired}`;
  return `RMSD ${of(pruned.rmsd)} over ${pruned.paired} of ${paired}, ${of(rmsd)} over all`;
}
