/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * A level of bloom's chain at twice the size of its input (dual filtering, Bjørge 2015): an 8-tap tent of the coarser
 * level (the axes at `uSpread` texels 1x, the diagonals at half of it 2x) and the level of the down chain at this size,
 * weighted (`uInputWeight`, `uLevelWeight`: a running average of the levels, which 8-bit targets clamp at 1 as a sum;
 * the last pass to the full size the tent alone, by the strength)
 */
export const up_frag = `
precision highp float;
precision highp int;

// the view in the input (\`uInputBounds\`, inset by half a texel): the clamp at the texture's edge where it is the whole
vec4 readInput(vec2 uv) {
    vec2 h = 0.5 * uInputTexSizeInv;
    return texture2D(tInput, clamp(uv, uInputBounds.xy + h, uInputBounds.zw - h));
}

void main(void) {
    vec2 uv = gl_FragCoord.xy * uTexSizeInv;
    vec2 p = uv * uInputRect.zw + uInputRect.xy;
    vec2 d = uInputTexSizeInv * uSpread;
    vec2 h = 0.5 * d;
    vec4 sum = readInput(p + vec2(-d.x, 0.0)) + readInput(p + vec2(d.x, 0.0))
        + readInput(p + vec2(0.0, -d.y)) + readInput(p + vec2(0.0, d.y))
        + 2.0 * (readInput(p + vec2(-h.x, -h.y)) + readInput(p + vec2(h.x, -h.y))
            + readInput(p + vec2(-h.x, h.y)) + readInput(p + vec2(h.x, h.y)));
    gl_FragColor = uInputWeight * sum / 12.0;
    // none in the last pass, whose view is elsewhere than the levels'
    if (uLevelWeight > 0.0) gl_FragColor += uLevelWeight * texture2D(tLevel, uv);
}
`;
