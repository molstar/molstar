/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * Levels of detail of the items drawn as quads (spheres, points), after `vModelPosition`: `lodFactor` the level's scale
 * (a coarser level's fewer items larger) faded at the level's range (1 without levels), `lodCulled` beyond the range
 */
/**
 * One level of detail an instance, of levels that are ranges of a mesh's indices (a level's draw: `uLod`'s scale not
 * 0), after `gl_Position` and with the instance's `transform`: as WebGPU's (`cull_level_instance_wgsl`). Over a band
 * before a boundary an instance is drawn at both levels, a fragment by one (`vLevelFade`, `fade_level`): 0 for the
 * whole instance, from 1 the coarser level's share of the pixels less 1, to -1 the same of the finer level's draw;
 * 8 more for a level of flat pieces, whose back faces are not drawn (`MeshLodLevel.flat`)
 */
export const cull_level_instance = `
vLevelFade = 0.0;
#if defined(dLevelBand)
    vLevelBand = vec3(0.0, 0.0, 1.0);
#endif
if (uLod.w != 0.0 && (uLod.x != 0.0 || uLod.y != 0.0)) {
    vec4 levelSphere = InvariantBoundingSphere;
    mat4 levelTransform = uObjectTransform * transform;
    vec3 levelCenter = (uModel * (levelTransform * vec4(levelSphere.xyz, 1.0))).xyz;
    float levelScale = sqrt(max(
        dot(levelTransform[0].xyz, levelTransform[0].xyz),
        max(dot(levelTransform[1].xyz, levelTransform[1].xyz), dot(levelTransform[2].xyz, levelTransform[2].xyz))
    ));
    // unscaled, as the instances are culled (any camera scale)
    float levelCenterDistance = (dot(uCameraPlane.xyz, levelCenter) + uCameraPlane.w) / uModelScale;
    // spread by the instance's placement (\`levelSpreadAt\`), as the quads' (\`assign_lod_factor\`)
    float levelSpread = levelSpreadAt(aTransform[3].xyz, uLevelSpread);
    float levelDistance = max(levelCenterDistance - levelSphere.w * levelScale, 0.0) * levelSpread;
    vec2 levelRange = uLod.xy;
    #if defined(dSegmented)
        // a member's own range where its levels start elsewhere than the object's (all members' together: a target's
        // far level from the smallest target's start), as the quads' (\`assign_lod_factor\`)
        vec4 levelStarts = aSegmentLevelStarts;
        if (levelStarts.x > 0.0) {
            vec4 levelStartsHigh = segmentLevelStartsHigh();
            float lo = segmentLevelStartOf(levelStarts, levelStartsHigh, uLodLevel);
            float hi = segmentLevelStartOf(levelStarts, levelStartsHigh, uLodLevel + 1);
            if (uLodView.x > 0.0 && lo < hi) {
                levelRange = vec2(lo * uLodView.x * (1.0 - uLod.z), min(hi * uLodView.x, 1.0e9));
            } else {
                levelRange = lo <= uLodView.y && uLodView.y < hi ? vec2(0.0, 1.0e9) : vec2(-2.0, -1.0);
            }
        }
    #endif
    #if defined(dLevelBand)
        // a band by each part's distance (\`LodFadeBy\` group, fragment): the instance kept where any of it is in the
        // range (its nearest point to its farthest), each fragment its side by its own distance (\`fade_level\`),
        // in its member's own range as here (a merged object's \`uLod\` is all its members' together)
        float levelFar = (levelCenterDistance + levelSphere.w * levelScale) * levelSpread;
        vLevelBand = vec3(levelRange, levelSpread);
        if (levelFar < levelRange.x || levelDistance >= levelRange.y) gl_Position.z = 2.0 * gl_Position.w;
    #else
    if (levelDistance < levelRange.x || levelDistance >= levelRange.y) {
        // move out of [ -w, +w ] to 'discard' in vert shader
        gl_Position.z = 2.0 * gl_Position.w;
    } else {
        // within the band the coarser of two levels fading in, before its end the finer one fading out, by its levels'
        // mode; a side at its size drawn whole (as WebGPU's)
        float levelFade = levelRangeFade(levelDistance, levelRange, uLod.z, uLodFade.x);
        vLevelFade = abs(levelFade) >= 3.0 ? 0.0 : levelFade;
    }
    #endif
    // a level of flat pieces (its scale below 0, a merged member's its own): 8 more
    #if defined(dSegmented)
        if (segmentLod(uLodLevel) < 0.0) vLevelFade += 8.0;
    #else
        if (uLod.w < 0.0) vLevelFade += 8.0;
    #endif
}
`;

export const assign_lod_factor = `
float lodFactor = 1.0;
bool lodCulled = false;
float lodFade = 0.0;
if (uLod.w != 0.0 && (uLod.x != 0.0 || uLod.y != 0.0)) {
    // members of a merged item can have different scales for the same lod level (item-count dependent)
    #if defined(dSegmented)
        float lodScale = segmentLod(uLodLevel);
    #else
        float lodScale = uLod.w;
    #endif
    // the distance unscaled, as the instances are culled (any camera scale); spread by the instance's placement
    // (\`levelSpreadAt\`): the instances at one distance change level over a range of distances
    float d = (dot(uCameraPlane.xyz, vModelPosition) + uCameraPlane.w) / uModelScale * levelSpreadAt(aTransform[3].xyz, uLevelSpread);
    vec2 levelRange = uLod.xy;
    #if defined(dSegmented)
        // a member's own ranges where its levels start elsewhere than the object's (all members' together): its starts
        // of levels 1 to 7 (Å a pixel covers) into distances by \`uLodView\`, as WebGPU's \`memberLodRange\`
        vec4 ownStarts = aSegmentLevelStarts;
        if (ownStarts.x > 0.0) {
            vec4 ownStartsHigh = segmentLevelStartsHigh();
            float lo = segmentLevelStartOf(ownStarts, ownStartsHigh, uLodLevel);
            float hi = segmentLevelStartOf(ownStarts, ownStartsHigh, uLodLevel + 1);
            if (uLodView.x > 0.0 && lo < hi) {
                levelRange = vec2(lo * uLodView.x * (1.0 - uLod.z), min(hi * uLodView.x, 1.0e9));
            } else {
                levelRange = lo <= uLodView.y && uLodView.y < hi ? vec2(0.0, 1.0e9) : vec2(-2.0, -1.0);
            }
        }
    #endif
    // \`uLod.z\` a level draw's share (the band before its boundary): its side by its levels' mode, at its size
    // (\`levelSizeFactor\`) or dithered (\`lodFade\`), as WebGPU's
    float levelFade = levelRangeFade(d, levelRange, uLod.z, uLodFade.x);
    lodFactor = lodScale * levelSizeFactor(levelFade);
    lodFade = abs(levelFade) >= 3.0 ? 0.0 : levelFade;
    lodCulled = d < levelRange.x || d > levelRange.y;
}
`;
