/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * `bounded(uv)`: `uv` clamped to the view's rectangle (`uBounds`, inset by half a texel of `uTexSizeInv`): no texel of
 * another view sharing the target is read, the clamp at the texture's edge where the view is the whole target
 */
export const bounded_uv_glsl = `
vec2 bounded(vec2 uv) {
    vec2 h = 0.5 * uTexSizeInv;
    return clamp(uv, uBounds.xy + h, uBounds.zw - h);
}
`;
