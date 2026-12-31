/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * What an object's own range (`lod`: min, max, overlap) counts in (`levels-of-detail.md` §1): `distance`, Å from the
 * camera plane, the overlap in Å; `screen`, the Å a CSS pixel covers at that distance (`LodView.layerScale` times it),
 * the overlap a share of each hand-over's boundary. By `screen` a hand-over is at one size on screen whatever the
 * field of view and the canvas's height, and an orthographic view's is where the perspective one's is
 */
export type LodUnit = 'distance' | 'screen';
export const LodUnits: readonly LodUnit[] = ['distance', 'screen'];

/**
 * The overlap `uLod` holds: as it is by distance, below 0 by size on screen (`-1 - share`). Why there: `uLod` is what
 * the merge key, the draw table and the culls read of a range, by its components. One below 0 by distance is none
 */
export function packLodOverlap(overlap: number, unit: LodUnit | undefined) {
  return unit === 'screen' ? -1 - getLodShare(overlap) : Math.max(overlap, 0);
}

/** `overlap` as a share of a boundary, 0 to 1: one in Å may be left where the unit alone was changed */
export function getLodShare(overlap: number) {
  return Math.min(Math.max(overlap, 0), 1);
}

/** Whether `lod` (`uLod`) is a range by size on screen (`packLodOverlap`) */
export function isScreenLod(lod: ArrayLike<number>) {
  return lod[2] < 0;
}

/**
 * The least and most distance (Å) `lod` (`uLod`) is drawn at in a view of `layerScale` (`LodView.layerScale`), into
 * `out`; both 0: at every distance, also by size on screen where the view's scale is not known
 */
export function getLodDistances(lod: ArrayLike<number>, layerScale: number | undefined, out: [number, number]) {
  const k = isScreenLod(lod) ? (layerScale ? 1 / layerScale : 0) : 1;
  out[0] = lod[0] * k;
  out[1] = lod[1] * k;
  return out;
}

/**
 * How wide a range fades in after its min and out before its max, in its unit: `overlap` at both by distance; by size
 * on screen the share of the boundary it is around, `B (1 - share / 2)` a min and `B (1 + share / 2)` a max, so that
 * two layers handing over at `B` fade over the same part. No fade in after a min behind the camera
 */
export function getLodFadeWidths(
  min: number,
  max: number,
  overlap: number,
  unit: LodUnit,
): [fadeIn: number, fadeOut: number] {
  if (overlap <= 0) return [0, 0];
  if (unit === 'distance') return [overlap, overlap];
  const share = getLodShare(overlap);
  return [(Math.max(min, 0) * share) / (1 - share / 2), (Math.max(max, 0) * share) / (1 + share / 2)];
}
