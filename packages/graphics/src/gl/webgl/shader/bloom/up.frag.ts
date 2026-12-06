/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * A level of bloom's chain at twice the size of its input (dual filtering, Bjørge 2015): an 8-tap tent of the coarser
 * level (the axes at `uSpread` texels 1x, the diagonals at half of it 2x) and the level of the down chain at this size,
 * weighted (`uInputWeight`, `uLevelWeight`: a running average of the levels, which 8-bit targets clamp at 1 as a sum;
 * the last pass to the full size the tent alone, by the strength). With `dContextInput` the coarser level is a tiled
 * frame's context's (`FrameContext`), the tile's uv mapped to it
 */
export const up_frag = `
precision highp float;
precision highp int;

// the view's rectangle (\`uBounds\`, inset by half a texel of the texture read, \`texSizeInv\`): no texel of another
// view sharing the target
vec2 bounded(vec2 uv, vec2 texSizeInv) {
    vec2 h = 0.5 * texSizeInv;
    return clamp(uv, uBounds.xy + h, uBounds.zw - h);
}

#ifdef dContextInput
    // the coarser level from a tiled frame's context: the tile's uv mapped to it (\`uInputUv\`), within the frame
    vec2 inputUv(vec2 uv) {
        return uv * uInputUv.xy + uInputUv.zw;
    }
    vec4 readInput(vec2 uv) {
        vec2 h = 0.5 * uInputTexSizeInv;
        return texture2D(tInput, clamp(uv, uInputBounds.xy + h, uInputBounds.zw - h));
    }
#else
    vec2 inputUv(vec2 uv) {
        return uv;
    }
    vec4 readInput(vec2 uv) {
        return texture2D(tInput, bounded(uv, uInputTexSizeInv));
    }
#endif

void main(void) {
    vec2 uv = gl_FragCoord.xy * uTexSizeInv;
    vec2 p = inputUv(uv);
    vec2 d = uInputTexSizeInv * uSpread;
    vec2 h = 0.5 * d;
    vec4 sum = readInput(p + vec2(-d.x, 0.0)) + readInput(p + vec2(d.x, 0.0))
        + readInput(p + vec2(0.0, -d.y)) + readInput(p + vec2(0.0, d.y))
        + 2.0 * (readInput(p + vec2(-h.x, -h.y)) + readInput(p + vec2(h.x, -h.y))
            + readInput(p + vec2(-h.x, h.y)) + readInput(p + vec2(h.x, h.y)));
    vec4 level = texture2D(tLevel, bounded(uv, uTexSizeInv));
    gl_FragColor = uInputWeight * sum / 12.0 + uLevelWeight * level;
}
`;
