/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * A level of bloom's chain at half the size of its input (dual filtering, Bjørge 2015): the center (a 2x2 texel average
 * at the bilinear read) at 4x, the diagonals at a texel at 1x; the first level Karis-weighted (`1 / (1 + luma)` a read,
 * Karis 2013), so a single bright texel does not flicker as it moves
 */
export const down_frag = `
precision highp float;
precision highp int;

// the view in the input (\`uInputBounds\`, inset by half a texel): the clamp at the texture's edge where it is the whole
vec4 readInput(vec2 uv) {
    vec2 h = 0.5 * uInputTexSizeInv;
    return texture2D(tInput, clamp(uv, uInputBounds.xy + h, uInputBounds.zw - h));
}

float karis(const in vec4 c) {
    return 1.0 / (1.0 + dot(c.rgb, vec3(0.2126, 0.7152, 0.0722)));
}

void main(void) {
    vec2 uv = gl_FragCoord.xy * uTexSizeInv * uInputRect.zw + uInputRect.xy;
    vec2 d = uInputTexSizeInv;
    vec4 c = readInput(uv);
    vec4 a = readInput(uv + vec2(-d.x, -d.y));
    vec4 b = readInput(uv + vec2(d.x, -d.y));
    vec4 e = readInput(uv + vec2(-d.x, d.y));
    vec4 f = readInput(uv + vec2(d.x, d.y));
    if (uKaris) {
        float wc = 4.0 * karis(c);
        float wa = karis(a);
        float wb = karis(b);
        float we = karis(e);
        float wf = karis(f);
        gl_FragColor = (c * wc + a * wa + b * wb + e * we + f * wf) / (wc + wa + wb + we + wf);
    } else {
        gl_FragColor = (4.0 * c + a + b + e + f) / 8.0;
    }
}
`;
