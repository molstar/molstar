/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * A band between two levels of detail, in both stages, as WebGPU's (`level_band_wgsl`, its functions by name):
 * `levelSizeFactor(fade)`, a band side's size; `levelFadeValue(mode, t, coarser)`, a side's fade by the levels' mode
 * at share `t` (the one rule); `levelRangeFade(d, range, share, mode)`, off the store a level draw's
 * side of the band at distance `d` by its levels' mode (`uLodFade.x`: a dither 1 + t fading in after its min, -1 - t
 * fading out before its max; none 0; size 3 + t, -3 - t), 0 outside the bands
 */
export const level_band = `
float levelSizeFactor(const in float fade) {
    if (abs(fade) < 3.0) return 1.0;
    float t = clamp(abs(fade) - 3.0, 0.0, 1.0);
    return fade > 0.0 ? t : 1.0 - t;
}

float levelFadeValue(const in float mode, const in float t, const in bool coarser) {
    if (mode == 1.0) return 0.0;
    float v = (mode == 2.0 ? 3.0 : 1.0) + t;
    return coarser ? v : -v;
}

float levelRangeFade(const in float d, const in vec2 range, const in float share, const in float mode) {
    if (share <= 0.0 || share >= 1.0) return 0.0;
    float boundary = range.x / (1.0 - share);
    if (d < boundary) return levelFadeValue(mode, clamp((d - range.x) / max(boundary - range.x, 1e-6), 0.0, 1.0), true);
    float end = range.y * (1.0 - share);
    if (d >= end) return levelFadeValue(mode, clamp((d - end) / max(range.y - end, 1e-6), 0.0, 1.0), false);
    return 0.0;
}
`;

/**
 * The dither between two levels of detail, as WebGPU's (`level_dither_wgsl`, its functions by name): a pixel drawn by
 * one of the two exactly where the other does not. `ditherThresholdAt(coord)`: the 4x4 ordered dither's threshold at
 * frame pixel `coord` (a bottom-left origin). `isOtherLevel(at, fade)`: whether a pixel of threshold `at` is the other
 * level's (`vLevelFade`: 0 the whole instance, from 1 the coarser level's share of the pixels less 1, to -1 the same of
 * the finer level's; from 3 or -3 a band side drawn whole at its size, `levelSizeFactor`, none dithered)
 */
export const level_dither = `
${level_band}

float ditherThresholdAt(const in vec2 coord) {
    const mat4 thresholds = mat4(
        1.0 / 17.0, 9.0 / 17.0, 3.0 / 17.0, 11.0 / 17.0,
        13.0 / 17.0, 5.0 / 17.0, 15.0 / 17.0, 7.0 / 17.0,
        4.0 / 17.0, 12.0 / 17.0, 2.0 / 17.0, 10.0 / 17.0,
        16.0 / 17.0, 8.0 / 17.0, 14.0 / 17.0, 6.0 / 17.0
    );
    int ci = int(intMod(coord.x, 4.0));
    int ri = int(intMod(coord.y, 4.0));
    #if __VERSION__ == 100
        vec4 i = vec4(float(ci * 4 + ri));
        vec4 v = thresholds[0] * vec4(equal(i, vec4(0.0, 1.0, 2.0, 3.0))) +
            thresholds[1] * vec4(equal(i, vec4(4.0, 5.0, 6.0, 7.0))) +
            thresholds[2] * vec4(equal(i, vec4(8.0, 9.0, 10.0, 11.0))) +
            thresholds[3] * vec4(equal(i, vec4(12.0, 13.0, 14.0, 15.0)));
        return v.x + v.y + v.z + v.w;
    #else
        return thresholds[ci][ri];
    #endif
}

bool isOtherLevel(const in float at, const in float fade) {
    if (fade == 0.0 || abs(fade) >= 3.0) return false;
    if (fade > 0.0) return at >= fade - 1.0;
    return at < -fade - 1.0;
}

/** the threshold of the fragment's pixel in the frame's pixels (\`uFrameRect\`), shifted by the view offset */
float ditherThreshold() {
    return ditherThresholdAt(gl_FragCoord.xy + uFrameRect.xy + uViewOffset * 0.25);
}
`;
