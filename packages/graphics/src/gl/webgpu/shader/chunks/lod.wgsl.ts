/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { LevelSpread } from '../../../renderable.js';

/**
 * An instance's factor on its distance for its level (`LevelSpread`), free of any binding: by its placement (its
 * transform's translation, `levelSpreadAt`), so a culling pass picks one level for it wherever it is drawn
 */
export const level_spread_wgsl = /* wgsl */ `
/** the least and the most of an instance's factor on its distance (\`levelSpreadOf\`) */
const LevelSpreadMin = ${1 - LevelSpread / 2};
const LevelSpreadMax = ${1 + LevelSpread / 2};

fn levelSpreadOf(key: u32) -> f32 {
    // none for a key of 0
    if (key == 0u) {
        return 1.0;
    }
    var x = key * 747796405u + 2891336453u;
    x = ((x >> ((x >> 28u) + 4u)) ^ x) * 277803737u;
    x = (x >> 22u) ^ x;
    // by 2^-24 multiplied (exact: a division may be approximate in a shader)
    return 1.0 + ${LevelSpread} * (f32(x >> 8u) * (1.0 / 16777216.0) - 0.5);
}

/** the factor of an instance placed at \`t\` (its translation, without a transient or animated one) */
fn levelSpreadAt(t: vec3<f32>) -> f32 {
    // in eighths of an Å, made positive (to 2^17 Å either way)
    let q = vec3<u32>(vec3<i32>(floor(t * 8.0)) + vec3<i32>(1048576));
    return levelSpreadOf((q.x * 73856093u) ^ (q.y * 19349663u) ^ (q.z * 83492791u));
}
`;

/**
 * Levels of detail of the items drawn as quads (spheres, points), free of any binding: shared by the render stages
 * (`assign_lod_factor_wgsl`) and compute kernels that draw the same items
 */
export const lod_at_wgsl = /* wgsl */ `
${level_spread_wgsl}
struct LodAt {
    /** the level's scale faded within the overlap at the ends of its range */
    factor: f32,
    /** beyond the range */
    culled: bool,
};

/**
 * A merged member's range of level \`j\` from its own level starts \`starts\` (levels 1 to 7, Å a pixel covers; past its
 * last level infinite) by the view \`view\` (\`uLodView\`: x the distance per Å a pixel covers, 0 orthographic; y the
 * view's pixel size), the range's start a band \`fade\` before it, as the object's (\`LodView.getRange\`,
 * none for a level that ends where it starts)
 */
fn memberLodRange(starts: array<f32, 7>, j: i32, view: vec2<f32>, fade: f32) -> vec2<f32> {
    let all = array<f32, 9>(0.0, starts[0], starts[1], starts[2], starts[3], starts[4], starts[5], starts[6], 3.0e38);
    let lo = all[clamp(j, 0, 7)];
    let hi = all[clamp(j, 0, 7) + 1];
    if (view.x > 0.0 && lo < hi) {
        return vec2<f32>(lo * view.x * (1.0 - fade), min(hi * view.x, 1.0e9));
    }
    if (lo <= view.y && view.y < hi) {
        return vec2<f32>(0.0, 1.0e9);
    }
    return vec2<f32>(-2.0, -1.0);
}

/** The level of range \`lod\` (min, max, overlap in Å: none at 0) and scale \`scale\` at distance \`d\` */
fn lodAt(d: f32, lod: vec3<f32>, scale: f32) -> LodAt {
    var factor = scale;
    if (lod.z > 0.0) {
        factor *= min(smoothstep(lod.x, lod.x + lod.z, d), 1.0 - smoothstep(lod.y - lod.z, lod.y, d));
    }
    return LodAt(factor, d < lod.x || d > lod.y);
}

/**
 * A level draw's band (\`uLod.z\`: a share of its boundary's distance, the range's min its start) as an overlap in Å
 * (\`lodAt\`'s): the boundary's distance times the share
 */
fn levelOverlap(min: f32, share: f32) -> f32 {
    return select(0.0, max(min, 0.0) * share / (1.0 - share), share > 0.0 && share < 1.0);
}
`;
