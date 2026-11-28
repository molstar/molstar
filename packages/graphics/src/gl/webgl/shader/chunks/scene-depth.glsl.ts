/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The opaque scene depth (the `depth` product) for a full-screen pass: `readSceneDepth(t, uv)`, a depth texture where
 * supported (`depthTextureSupport`), packed `rgba` otherwise, in [0, 1] with near 1 and far 0 (reversed); and
 * `sceneDepthToClipZ(depth)`, its clip space z, for matrices tagged `depthRange` (`UniformSpec`), as the backend's clip
 * range is (`clipZeroToOne`). The built-ins' own are in the common chunk
 */
export const scene_depth_glsl = `
float readSceneDepth(const in sampler2D t, const in vec2 uv) {
    #ifdef depthTextureSupport
        return texture2D(t, uv).r;
    #else
        return dot(texture2D(t, uv), (255.0 / 256.0) / vec4(256.0 * 256.0 * 256.0, 256.0 * 256.0, 256.0, 1.0));
    #endif
}

float sceneDepthToClipZ(const in float depth) {
    #ifdef clipZeroToOne
        return depth;
    #else
        return depth * 2.0 - 1.0;
    #endif
}
`;
