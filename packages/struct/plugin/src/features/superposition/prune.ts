/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The fit without the pairs that lie far apart (plugin › Tools › Superposition, Pruned), by ChimeraX's documented rule:
// what a paper quotes, "0.42 Å over 193 of 196".

import type { Mat4 } from '@molstar/core/math/linear-algebra';
import { MinimizeRmsd } from '@molstar/core/math/linear-algebra/3d/minimize-rmsd';

export type Pairs = Pick<MinimizeRmsd.Input, 'a' | 'b'>;

export interface PrunedFit {
  readonly matrix: Mat4;
  readonly rmsd: number;
  readonly paired: number;
}

/** (Å) A pair farther apart than this is dropped. */
const Cutoff = 2;
/** Fewer pairs leave a turn open. */
const Fewest = 3;

/** The squared distance of each pair, `b` moved by `matrix`. */
function squared({ a, b }: Pairs, m: Mat4): Float64Array {
  const out = new Float64Array(a.x.length);
  for (let i = 0; i < out.length; i++) {
    const [x, y, z] = [b.x[i], b.y[i], b.z[i]];
    const dx = m[0] * x + m[4] * y + m[8] * z + m[12] - a.x[i];
    const dy = m[1] * x + m[5] * y + m[9] * z + m[13] - a.y[i];
    const dz = m[2] * x + m[6] * y + m[10] * z + m[14] - a.z[i];
    out[i] = dx * dx + dy * dy + dz * dz;
  }
  return out;
}

/** Å, of all pairs with `b` moved by `matrix`. */
export function rmsdOf(pairs: Pairs, matrix: Mat4): number {
  const d = squared(pairs, matrix);
  return Math.sqrt(d.reduce((sum, v) => sum + v, 0) / d.length);
}

/**
 * Fits, drops the farthest, and fits again until no pair is over 2 Å: at each round a tenth of the pairs, or half of
 * those over it, whichever is fewer. Undefined: too few are left.
 */
export function prunedFit(pairs: Pairs): PrunedFit | undefined {
  let kept = Array.from({ length: pairs.a.x.length }, (_, i) => i);
  const only = (p: MinimizeRmsd.Positions) => ({
    x: kept.map((i) => p.x[i]),
    y: kept.map((i) => p.y[i]),
    z: kept.map((i) => p.z[i]),
  });
  while (kept.length >= Fewest) {
    const fit = MinimizeRmsd.compute({ a: only(pairs.a), b: only(pairs.b) });
    if (Number.isNaN(fit.rmsd)) return undefined;
    const d = squared(pairs, fit.bTransform);
    kept.sort((i, j) => d[i] - d[j]);
    const near = kept.findIndex((i) => d[i] > Cutoff * Cutoff);
    if (near < 0) {
      // (measured, as the RMSD over all is: the fit's own is a root of a small difference, 0.01 Å off for the same atoms)
      const rmsd = Math.sqrt(kept.reduce((sum, i) => sum + d[i], 0) / kept.length);
      return { matrix: fit.bTransform, rmsd, paired: kept.length };
    }
    kept = kept.slice(0, Math.max(Math.floor(kept.length * 0.9), Math.floor((near + kept.length) / 2)));
  }
  return undefined;
}
