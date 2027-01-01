/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { common } from './chunks/common.glsl.js';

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
export const volumeLevels_frag = `
precision highp float;
precision highp int;

${common}

const float Between = 0.2113249;
// sqrt(1 + 8 Between^2)
const float SlopeScale = 1.1650;

// what the cells from \`first\` on cover of a texel along an axis, \`cells\` (at most two) wide from \`start\` on
vec3 weightsOf(const in float start, const in float first, const in float cells) {
    vec3 starts = first + vec3(0.0, 1.0, 2.0);
    return max(min(starts + 1.0, vec3(start + cells)) - max(starts, vec3(start)), vec3(0.0)) / cells;
}

void main(void) {
    vec3 size = uGridTexDim;
    vec3 cells = size / uLevelDim;
    vec3 start = vec3(floor(gl_FragCoord.xy), uSlice) * cells;
    vec3 first = floor(start);
    vec3 wx = weightsOf(start.x, first.x, cells.x);
    vec3 wy = weightsOf(start.y, first.y, cells.y);
    vec3 wz = weightsOf(start.z, first.z, cells.z);
    vec3 sum = vec3(0.0);
    vec3 colors = vec3(0.0);
    float v[8];
    for (int k = 0; k < 3; ++k) {
        for (int j = 0; j < 3; ++j) {
            for (int i = 0; i < 3; ++i) {
                float weight = wx[i] * wy[j] * wz[k];
                // (past the grid where an axis has no third one)
                if (weight <= 0.0 && max(i, max(j, k)) > 1) continue;
                // to either side as often
                vec3 side = vec3(((ivec3(i, j, k) + ivec3(j, k, i)) & ivec3(1)) * 2 - 1);
                float value = textureLod(tGridTex, (first + 0.5 + vec3(i, j, k) + side * Between) / size, 0.0).r;
                // (the table's entries at its texels' centers, as the ray marcher's pre-integrated one)
                float opacity = textureLod(tTransferTex, vec2((value * 255.0 + 0.5) / 256.0, 0.0), 0.0).r;
                sum += weight * vec3(opacity, value, opacity >= 0.01 ? opacity : 0.0);
                #ifdef dUsePalette
                    // (as the ray marcher reads it)
                    float paletteValue = (value - uPaletteDomain[0]) / (uPaletteDomain[1] - uPaletteDomain[0]);
                    vec4 color = textureLod(tPalette, vec2(clamp(paletteValue, 0.0, 1.0), 0.0), 0.0);
                    #ifdef dLinearColor
                        color = sRGBToLinear(color);
                    #endif
                    colors += weight * opacity * color.rgb;
                #endif
                if (max(i, max(j, k)) < 2) v[i + 2 * j + 4 * k] = value;
            }
        }
    }
    vec4 dx = vec4(v[1], v[3], v[5], v[7]) - vec4(v[0], v[2], v[4], v[6]);
    vec4 dy = vec4(v[2], v[3], v[6], v[7]) - vec4(v[0], v[1], v[4], v[5]);
    vec4 dz = vec4(v[4], v[5], v[6], v[7]) - vec4(v[0], v[1], v[2], v[3]);
    // (the values are not a cell apart: by what an even slope gives)
    float slope = sqrt((dot(dx, dx) + dot(dy, dy) + dot(dz, dz)) / 4.0) / SlopeScale;
    gl_FragColor = vec4(sum, slope);
    #ifdef dUsePalette
        gl_FragData[1] = vec4(colors, 1.0);
    #endif
}
`;
