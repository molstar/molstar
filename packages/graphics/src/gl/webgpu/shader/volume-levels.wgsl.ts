/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { srgb_to_linear_wgsl } from './chunks/common.wgsl.js';
import { quad_vert_wgsl, texture_sample_wgsl } from './chunks/quad.wgsl.js';

/**
 * A slice of the first coarser level of a direct volume (`direct-volume-levels.ts`): the opacity the transfer function
 * gives the values of the cells a texel covers, averaged, and their mean value. By what each covers of it, up to two
 * cells an axis, in parts of three: no cell counts more than another. The values are read between
 * the cells, as the ray marcher reads them: at the cells themselves noise is stronger than any ray sees it, and a
 * transfer function of the high values alone makes that opaque. `Between` (1/2 - 1/sqrt(12)) of a cell away along each
 * axis noise is as strong as in the mean over all positions.
 *
 * With the opacity of the values the ray marcher lights (from 0.01 on), and how steep the values are on average: what
 * of a level's own gradient is left of it tells how much of the detail it still shows. And, colored by value
 * (`dUsePalette`), the colors times the opacity: what shows of a level has the colors of what shows of its cells
 */
export const volume_levels_wgsl = /* wgsl */ `
${srgb_to_linear_wgsl}
${quad_vert_wgsl}
${texture_sample_wgsl('tTransferTex')}
#if defined(dUsePalette)
    ${texture_sample_wgsl('tPalette')}
#endif

struct LevelsOutput {
    @location(0) level: vec4<f32>,
    #if defined(dUsePalette)
        @location(1) colors: vec4<f32>,
    #endif
};

const Between = 0.2113249;
// sqrt(1 + 8 Between^2)
const SlopeScale = 1.1650;

/** what the cells from \`first\` on cover of a texel along an axis, \`cells\` (at most two) wide from \`start\` on */
fn weightsOf(start: f32, first: f32, cells: f32) -> vec3<f32> {
    let starts = first + vec3<f32>(0.0, 1.0, 2.0);
    return max(min(starts + 1.0, vec3<f32>(start + cells)) - max(starts, vec3<f32>(start)), vec3<f32>(0.0)) / cells;
}

fn valueAt(uvw: vec3<f32>) -> f32 {
    #if defined(dLinear_tGridTex)
        return textureSampleLevel(tGridTex, sLinear, uvw, 0.0).r;
    #else
        let size = vec3<i32>(textureDimensions(tGridTex));
        return textureLoad(tGridTex, clamp(vec3<i32>(floor(uvw * vec3<f32>(size))), vec3<i32>(0), size - 1), 0).r;
    #endif
}

@fragment
fn fragmentMain(in: VertexOutput) -> LevelsOutput {
    let size = uObject.uGridTexDim;
    let cells = size / uObject.uLevelDim;
    let start = vec3<f32>(floor(in.position.xy), uObject.uSlice) * cells;
    let first = floor(start);
    let wx = weightsOf(start.x, first.x, cells.x);
    let wy = weightsOf(start.y, first.y, cells.y);
    let wz = weightsOf(start.z, first.z, cells.z);
    var sum = vec3<f32>(0.0);
    var colors = vec3<f32>(0.0);
    var v: array<f32, 8>;
    for (var k = 0; k < 3; k++) {
        for (var j = 0; j < 3; j++) {
            for (var i = 0; i < 3; i++) {
                let weight = wx[i] * wy[j] * wz[k];
                // (past the grid where an axis has no third one)
                if (weight <= 0.0 && max(i, max(j, k)) > 1) {
                    continue;
                }
                // to either side as often
                let side = vec3<f32>(((vec3<i32>(i, j, k) + vec3<i32>(j, k, i)) & vec3<i32>(1)) * 2 - 1);
                let value = valueAt((first + 0.5 + vec3<f32>(vec3<i32>(i, j, k)) + side * Between) / size);
                // (the table's entries at its texels' centers, as the ray marcher's pre-integrated one)
                let opacity = sample_tTransferTex(vec2<f32>((value * 255.0 + 0.5) / 256.0, 0.0)).r;
                sum += weight * vec3<f32>(opacity, value, select(0.0, opacity, opacity >= 0.01));
                #if defined(dUsePalette)
                    // (as the ray marcher reads it)
                    let domain = uObject.uPaletteDomain;
                    let paletteValue = clamp((value - domain.x) / (domain.y - domain.x), 0.0, 1.0);
                    let color = sample_tPalette(vec2<f32>(paletteValue, 0.0)).rgb;
                    #if defined(dLinearColor)
                        colors += weight * opacity * sRGBToLinear3(color);
                    #else
                        colors += weight * opacity * color;
                    #endif
                #endif
                if (max(i, max(j, k)) < 2) {
                    v[i + 2 * j + 4 * k] = value;
                }
            }
        }
    }
    let dx = vec4<f32>(v[1], v[3], v[5], v[7]) - vec4<f32>(v[0], v[2], v[4], v[6]);
    let dy = vec4<f32>(v[2], v[3], v[6], v[7]) - vec4<f32>(v[0], v[1], v[4], v[5]);
    let dz = vec4<f32>(v[4], v[5], v[6], v[7]) - vec4<f32>(v[0], v[1], v[2], v[3]);
    // (the values are not a cell apart: by what an even slope gives)
    let slope = sqrt((dot(dx, dx) + dot(dy, dy) + dot(dz, dz)) / 4.0) / SlopeScale;
    var out: LevelsOutput;
    out.level = vec4<f32>(sum, slope);
    #if defined(dUsePalette)
        out.colors = vec4<f32>(colors, 1.0);
    #endif
    return out;
}
`;
