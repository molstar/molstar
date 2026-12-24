/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The dither between two levels of detail, one function for the fragments and the sphere raster: a pixel drawn by one
 * of the two exactly where the other does not. `ditherThresholdAt(coord)`: the 4x4 ordered dither's threshold at frame
 * pixel `coord` (a bottom-left origin as on WebGL: `ditherThreshold`'s, the raster's by its view's origin).
 * `isOtherLevel(at, fade)`: whether a pixel of threshold `at` is the other level's (`vLevelFade`: 0 the whole instance,
 * from 1 the coarser level's share of the pixels less 1, to -1 the same of the finer level's; from 3 or -3 a band side
 * drawn whole at its size, `levelSizeFactor`, none dithered; from 2^23 or -2^23 a band taken by each part's distance,
 * `level_band_wgsl`, resolved by `levelBandAt`). `levelFadeCode` and `levelFadeOf`: a fade in 16 bits and back (the
 * sphere raster's chunks; a band by part in 25, `levelCodeAt`)
 */
export const level_band_wgsl = /* wgsl */ `
const LevelBandBase = 8388608.0;

/** whether a fade is a band taken by each part's distance (\`levelBandFade\`) */
fn isLevelBand(fade: f32) -> bool {
    return abs(fade) >= LevelBandBase;
}

/**
 * a band's fade taken by each part's distance (\`LodFadeBy\` group, fragment): its end \`end\` (unspread: the next
 * stage's near end over the copy's spread) in 14 bits (6 of its exponent from 2^-8, 8 of its mantissa, rounded), its
 * share in 8, its size's bit above; 2^23 more, its sign the coarser side's. An integer below 2^24: exact as an f32
 */
fn levelBandFade(end: f32, share: u32, size: bool, coarser: bool) -> f32 {
    let b = bitcast<u32>(max(end, 0.0)) + 0x4000u;
    let e = u32(clamp(i32((b >> 23u) & 0xffu) - 119, 0, 63));
    let payload = (e << 8u) | ((b >> 15u) & 0xffu) | ((share & 0xffu) << 14u) | select(0u, 0x400000u, size);
    let v = LevelBandBase + f32(payload);
    return select(-v, v, coarser);
}

/** a band's share at unspread distance \`x\` (\`levelBandFade\`), unclamped: 0 at its start, 1 at its end */
fn levelBandT(fade: f32, x: f32) -> f32 {
    let payload = u32(abs(fade) - LevelBandBase);
    let end = bitcast<f32>(((((payload >> 8u) & 0x3fu) + 119u) << 23u) | ((payload & 0xffu) << 15u));
    let start = end * (1.0 - f32((payload >> 14u) & 0xffu) / 255.0);
    return (x - start) / max(end - start, 1e-6);
}

/**
 * a band's side's fade (\`vLevelFade\`) by its levels' mode (\`LodFadeModes\`: the store's \`stageMode\`, off it
 * \`uLodFade.x\`) at share \`t\`: a dither 1 + t the coarser's, -1 - t the finer's; none 0 (drawn whole); its size
 * 3 + t, -3 - t (\`levelSizeFactor\`). The one rule of the page store's cull and the level draws off it
 */
fn levelFadeValue(mode: u32, t: f32, coarser: bool) -> f32 {
    if (mode == 1u) { return 0.0; }
    let v = select(1.0, 3.0, mode == 2u) + t;
    return select(-v, v, coarser);
}

/** the band side's fade at \`x\`, as the cull's for a copy (\`levelFadeValue\`: t in 14 bits); any other fade as it is */
fn levelBandAt(fade: f32, x: f32) -> f32 {
    if (!isLevelBand(fade)) {
        return fade;
    }
    let payload = u32(abs(fade) - LevelBandBase);
    let t = f32(u32(round(clamp(levelBandT(fade, x), 0.0, 1.0) * 16383.0))) / 16383.0;
    return levelFadeValue(select(0u, 2u, (payload & 0x400000u) != 0u), t, fade > 0.0);
}

/**
 * Off the store, a level draw's side of the band at distance \`d\` (\`uLod\`: its range \`range\`, from a band \`share\` of its
 * boundary's distance before it) by its levels' mode \`mode\` (\`uLodFade.x\`, \`LodFadeModes\`), as the page store's cull
 * writes a side (\`levelFadeValue\`): fading in after its min a dither 1 + t, fading out before its max -1 - t; none
 * 0; size 3 + t, -3 - t (\`levelSizeFactor\`). 0 outside the bands
 */
fn levelRangeFade(d: f32, range: vec2<f32>, share: f32, mode: u32) -> f32 {
    if (share <= 0.0 || share >= 1.0) {
        return 0.0;
    }
    let boundary = range.x / (1.0 - share);
    if (d < boundary) {
        return levelFadeValue(mode, clamp((d - range.x) / max(boundary - range.x, 1e-6), 0.0, 1.0), true);
    }
    let end = range.y * (1.0 - share);
    if (d >= end) {
        return levelFadeValue(mode, clamp((d - end) / max(range.y - end, 1e-6), 0.0, 1.0), false);
    }
    return 0.0;
}
`;

export const level_dither_wgsl = /* wgsl */ `
${level_band_wgsl}
fn ditherThresholdAt(coord: vec2<f32>) -> f32 {
    let thresholds = mat4x4<f32>(
        1.0 / 17.0, 9.0 / 17.0, 3.0 / 17.0, 11.0 / 17.0,
        13.0 / 17.0, 5.0 / 17.0, 15.0 / 17.0, 7.0 / 17.0,
        4.0 / 17.0, 12.0 / 17.0, 2.0 / 17.0, 10.0 / 17.0,
        16.0 / 17.0, 8.0 / 17.0, 14.0 / 17.0, 6.0 / 17.0
    );
    return thresholds[i32(coord.x) % 4][i32(coord.y) % 4];
}

fn isOtherLevel(at: f32, fade: f32) -> bool {
    if (fade == 0.0 || abs(fade) >= 3.0) {
        return false;
    }
    if (fade > 0.0) {
        return at >= fade - 1.0;
    }
    return at < -fade - 1.0;
}

/** a band side's size (a fade from 3 or -3): its share, t fading in (the coarser), 1 - t out; else 1 */
fn levelSizeFactor(fade: f32) -> f32 {
    if (abs(fade) < 3.0) {
        return 1.0;
    }
    let t = clamp(abs(fade) - 3.0, 0.0, 1.0);
    return select(1.0 - t, t, fade > 0.0);
}

/**
 * t in 14 bits, the coarser side's bit above, a size's above that; a band by each part's distance (\`isLevelBand\`) its
 * 23 bits, the coarser side's bit above, 2^24 more (25 bits: \`levelBandOfCode\`)
 */
fn levelFadeCode(fade: f32) -> u32 {
    if (fade == 0.0) { return 0u; }
    if (isLevelBand(fade)) {
        return 0x1000000u | select(0u, 0x800000u, fade > 0.0) | u32(abs(fade) - LevelBandBase);
    }
    let size = abs(fade) >= 3.0;
    let t = u32(round(clamp(abs(fade) - select(1.0, 3.0, size), 0.0, 1.0) * 16383.0));
    return t | select(0u, 0x4000u, fade > 0.0) | select(0u, 0x8000u, size);
}

fn levelFadeOf(code: u32) -> f32 {
    if (code == 0u) { return 0.0; }
    let v = select(1.0, 3.0, (code & 0x8000u) != 0u) + f32(code & 0x3fffu) / 16383.0;
    return select(-v, v, (code & 0x4000u) != 0u);
}

/** a raster code's fade at \`x\` (\`levelFadeCode\`): a band by each part's distance resolved there, as the vertex stage's */
fn levelCodeAt(code: u32, x: f32) -> u32 {
    if ((code & 0x1000000u) == 0u) {
        return code;
    }
    let v = LevelBandBase + f32(code & 0x7fffffu);
    return levelFadeCode(levelBandAt(select(-v, v, (code & 0x800000u) != 0u), x));
}
`;
