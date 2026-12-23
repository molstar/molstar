/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Levels by size on screen (`levels-of-detail.md` §6): `y` the Å a CSS pixel covers at a distance; a stage of any kind
// starts where its own error reaches its tolerance in pixels of `y`, not on bands shared by kinds. The graphics modes'
// pixel sizes, the atom they are chosen for, and a template copy's coarse levels by halvings of its spacing (on the
// CPU and in WGSL, `spacing_wgsl`).

/** A carbon's van der Waals radius: the nominal sphere radius levels by size on screen are chosen for (atoms) */
export const LodNominalRadius = 1.7;

/** The pixel sizes of the graphics modes (`lodPixelSize`): the smallest sphere drawn, in CSS pixels */
export const LodPixelPresets = { performance: 6, balanced: 4, quality: 3, ultra: 1.5 } as const;
export type LodPixelPreset = keyof typeof LodPixelPresets;

/**
 * The Å a CSS pixel covers where an atom (`LodNominalRadius`) is `pixelSize` pixels across, `2 r₀ / D` in f32: under it
 * a template copy is whole, as a sphere level 0 is
 */
export function getLodBase(pixelSize: number) {
  return Math.fround((2 * LodNominalRadius) / pixelSize);
}

/** `getLodBase` of levels by size on screen (their pixel size), the default pixel size's (`quality`) for others or none */
export function getLodLevelsBase(levels: { readonly pixelSize?: number } | undefined) {
  const pixelSize = levels?.pixelSize ?? 0;
  return getLodBase(pixelSize > 0 ? pixelSize : LodPixelPresets.quality);
}

/**
 * The halvings of a stage that coarsens by halving, its stage `l` of error `error · 2^l` (a template's coarse level `l`
 * of its spacing `error`: its sample's spacing twice its level's before), drawn at `y` for a tolerance of `tolerance`
 * pixels: the most `l` up to `most` whose error `y` allows (`getSpacingAllowance`), 0 where none; each level from its
 * own distance (`spacingHalvings` in WGSL)
 */
export function getSpacingHalvings(error: number, y: number, tolerance: number, y0: number, most: number) {
  const allowance = getSpacingAllowance(y, tolerance, y0);
  let l = 0;
  let e = Math.fround(2 * error);
  while (l < most && e <= allowance) {
    l += 1;
    e = Math.fround(2 * e);
  }
  return l;
}

/**
 * The largest error of a stage that coarsens by halving `y` (Å a CSS pixel covers) allows for a tolerance of
 * `tolerance` pixels: `tolerance · y` in f32, as in WGSL; none under `y0` (`getLodBase`), where a copy is whole
 * (`spacingAllowance`)
 */
export function getSpacingAllowance(y: number, tolerance: number, y0: number) {
  if (!(y >= y0)) return 0;
  return Math.fround(Math.fround(tolerance) * Math.fround(y));
}

/** The halvings in WGSL: `spacingAllowance` and `spacingHalvings`, as on the CPU */
export const spacing_wgsl = /* wgsl */ `
/** the largest error of a stage that coarsens by halving y allows for a tolerance of \`tolerance\` pixels, none under y0 */
fn spacingAllowance(y: f32, tolerance: f32, y0: f32) -> f32 {
    if (!(y >= y0)) {
        return 0.0;
    }
    return tolerance * y;
}

/** the most halvings l up to \`most\` of a stage of error \`error · 2^l\` that \`allowance\` allows, 0 where none */
fn spacingHalvings(error: f32, allowance: f32, most: u32) -> u32 {
    var l = 0u;
    var e = 2.0 * error;
    for (; l < most && e <= allowance; l++) {
        e = 2.0 * e;
    }
    return l;
}
`;

/**
 * How a draw uses a band's share `t` where two levels overlap (`LodLevelsValue.fadeMode`): `dither` keeps its pixels of
 * the shared threshold (complements where both sides dither over the same band), `none` draws whole, `size` scales its
 * spheres by the share it has (`t` fading in, `1 - t` out)
 */
export type LodFadeMode = 'dither' | 'none' | 'size';
/** the modes' codes (the stage rows', `StageModeShift`): the default 0 */
export const LodFadeModes: readonly LodFadeMode[] = ['dither', 'none', 'size'];

/**
 * Where a band's share is taken (`LodLevelsValue.fadeBy`): `instance`, one distance a copy (its nearest point or its
 * centre, as it is culled: the cheapest, a copy changing as a whole); `group` and `fragment`, the distance of each
 * part drawn (a sphere's centre; a mesh's vertex, linear in it, so as of its fragment), the change sweeping through a
 * large copy. Spheres take `fragment` as `group` (their size, and the raster's, by their centre)
 */
export type LodFadeBy = 'instance' | 'group' | 'fragment';
/** the codes (the stage rows', `StageByShift`): the default 0 */
export const LodFadeBys: readonly LodFadeBy[] = ['instance', 'group', 'fragment'];
