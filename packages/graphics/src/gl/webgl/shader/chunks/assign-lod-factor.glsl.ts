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
 * 0), after `gl_Position` and with the instance's `transform`: as WebGPU's (`cull_level_instance_wgsl`)
 */
export const cull_level_instance = `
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
    float levelDistance = max(levelCenterDistance - levelSphere.w * levelScale, 0.0);
    // a level's range begins a band before its boundary (\`z\` its share: the fade between levels, WebGPU's); here an
    // instance switches at the boundary
    if (levelDistance < uLod.x / (1.0 - uLod.z) || levelDistance >= uLod.y) {
        // move out of [ -w, +w ] to 'discard' in vert shader
        gl_Position.z = 2.0 * gl_Position.w;
    }
}
`;

export const assign_lod_factor = `
float lodFactor = 1.0;
bool lodCulled = false;
if (uLod.w != 0.0 && (uLod.x != 0.0 || uLod.y != 0.0)) {
    // members of a merged item can have different scales for the same lod level (item-count dependent)
    #if defined(dSegmented)
        float lodScale = uLodLevel == 0 ? aSegmentLod.x : (uLodLevel == 1 ? aSegmentLod.y : (uLodLevel == 2 ? aSegmentLod.z : aSegmentLod.w));
    #else
        float lodScale = uLod.w;
    #endif
    // the distance unscaled, as the instances are culled (any camera scale)
    float d = (dot(uCameraPlane.xyz, vModelPosition) + uCameraPlane.w) / uModelScale;
    lodFactor = min(
        smoothstep(uLod.x, uLod.x + uLod.z, d),
        1.0 - smoothstep(uLod.y - uLod.z, uLod.y, d)
    ) * lodScale;
    lodCulled = d < uLod.x || d > uLod.y;
}
`;
