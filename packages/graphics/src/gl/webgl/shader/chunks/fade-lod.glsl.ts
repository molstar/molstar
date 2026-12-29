/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The dithered fade at the object's lod distances (`uLodRange`: min, max, overlap; with levels too, whose draws' `uLod`
 * are their own), only where it has them (`dLodFade`): fading in over the overlap after its min it keeps the pixels
 * below its share, fading out before its max those at or above it, so that where one object's max less the overlap is
 * another's min, with the same overlap, each pixel is drawn by one (as WebGPU's `fadeLod`). No max where it is 0
 */
function fadeLodAt(distance: string) {
  return `
#if defined(dLodFade)
if (uLodRange.x != 0.0 || uLodRange.y != 0.0) {
    // by size on screen (w) the overlap a share of each boundary (\`getLodFadeWidths\`)
    bool screen = uLodRange.w != 0.0;
    float d = screen ? (${distance}) * uLayerScale : ${distance};
    bool bounded = uLodRange.y > 0.0;
    if (d < uLodRange.x || (bounded && d > uLodRange.y)) {
        discard;
    }
    if (uLodRange.z > 0.0) {
        float z = uLodRange.z;
        float fadeIn = screen ? max(uLodRange.x, 0.0) * (z / (1.0 - z * 0.5)) : z;
        float fadeOut = screen ? uLodRange.y * (z / (1.0 + z * 0.5)) : z;
        float shareIn = d < uLodRange.x + fadeIn ? smoothstep(uLodRange.x, uLodRange.x + fadeIn, d) : 1.0;
        float shareOut = bounded && d > uLodRange.y - fadeOut
            ? smoothstep(uLodRange.y - fadeOut, uLodRange.y, d)
            : 0.0;

        #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
            // in the frame's pixels (uFrameRect, a tile of an image dithers as the whole frame), shifted by the view
            // offset during multi-sample rendering to allow for blending (\`ditherThreshold\`)
            float at = ditherThreshold();
            if (at >= shareIn || at < shareOut) {
                discard;
            }
        #else
            if (min(shareIn, 1.0 - shareOut) < uPickingAlphaThreshold) {
                discard;
            }
        #endif
    }
}
#endif
`;
}

export const fade_lod = fadeLodAt('(dot(uCameraPlane.xyz, vModelPosition) + uCameraPlane.w) / uModelScale');

/**
 * `fade_lod` by the instance's distance where the object fades by its instances (`dLodFadeInstance`,
 * `lod_instance_distance`), as WebGPU's `fade_lod_wgsl`: its visuals at one distance alike
 */
export const fade_lod_instance = `
#if defined(dLodFadeInstance)
${fadeLodAt('vLodDistance')}
#else
${fade_lod}
#endif
`;

/**
 * The instance's distance for its fade (`dLodFadeInstance`), in the vertex stage after `transform` (the instance's):
 * its bounding sphere's center, unscaled as the fragments' (`fade_lod`), as WebGPU's `lod_instance_distance_wgsl`
 */
export const lod_instance_distance = (transform: string) => `
#if defined(dLodFadeInstance)
    vec4 lodSphere = InvariantBoundingSphere;
    vec3 lodCenter = (uModel * (uObjectTransform * (${transform} * vec4(lodSphere.xyz, 1.0)))).xyz;
    vLodDistance = (dot(uCameraPlane.xyz, lodCenter) + uCameraPlane.w) / uModelScale;
#endif
`;

/** The instance's distance's varying (`lod_instance_distance`), `out` in the vertex stage and `in` in the fragment's */
export const lod_instance_varying = (dir: 'in' | 'out') => `
#if defined(dLodFadeInstance)
    #if __VERSION__ == 100
        varying float vLodDistance;
    #else
        flat ${dir} float vLodDistance;
    #endif
#endif
`;

/**
 * Whether a fragment of an instance between two levels of detail is the other level's (`vLevelFade`,
 * `cull_level_instance`, `isOtherLevel`), as WebGPU's `fadeLevel`: the coarser level's below one threshold, the
 * finer's from it on, so every pixel once; in every variant. With a band by each part's distance (`dLevelBand`) the
 * fragment's own side
 */
export const fade_level = `
#if defined(dLevelBand)
    // a band by each part's distance: the level draw's side at the fragment's (\`levelRangeFade\`, a side at its size
    // drawn whole) spread by the instance's factor, in the instance's range (\`vLevelBand\`: its member's own), dropped
    // outside it, as WebGPU's \`level_band_fragment_wgsl\`
    float levelFade = 0.0;
    if (uLod.w != 0.0 && (uLod.x != 0.0 || uLod.y != 0.0)) {
        float bandD = (dot(uCameraPlane.xyz, vModelPosition) + uCameraPlane.w) / uModelScale * vLevelBand.z;
        if (bandD < vLevelBand.x || bandD >= vLevelBand.y) discard;
        levelFade = levelRangeFade(bandD, vLevelBand.xy, uLod.z, uLodFade.x);
        if (abs(levelFade) >= 3.0) levelFade = 0.0;
    }
#else
    // less a flat level's 8 (0 but for the interpolation without \`flat\`)
    float levelFade = vLevelFade - (vLevelFade > 4.0 ? 8.0 : 0.0);
    if (abs(levelFade) < 0.5) levelFade = 0.0;
#endif
if (levelFade != 0.0 && isOtherLevel(ditherThreshold(), levelFade)) {
    discard;
}
`;
