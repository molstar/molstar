/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The glow light's cells halved: per cell the average of the 2x2 cells of the level below (`uInSize` of them, those
 * past its last none: the light outside the image), premultiplied as they are, so every emitting pixel counts at any
 * cell size
 */
export const down_frag = `
precision highp float;

void main(void) {
    // the pair from the frame's grid (\`uInShift\`): none before the first
    vec2 base = floor(gl_FragCoord.xy) * 2.0 - uInShift;
    vec4 sum = vec4(0.0);
    for (int j = 0; j < 2; ++j) {
        for (int i = 0; i < 2; ++i) {
            vec2 c = base + vec2(float(i), float(j));
            if (c.x >= 0.0 && c.y >= 0.0 && c.x < uInSize.x && c.y < uInSize.y) sum += texture2D(tIn, (c + 0.5) / uInSize);
        }
    }
    gl_FragColor = sum * 0.25;
}
`;
