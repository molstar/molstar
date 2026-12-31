/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { depth_wgsl } from './chunks/depth.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { quad_vert_wgsl, texture_read_wgsl } from './chunks/quad.wgsl.js';
import { outline_read_wgsl, pack_2x4_wgsl } from './outlines.wgsl.js';
import type { DefineLookup } from '../../renderable/schema.js';

/** The textures a variant reads through `read_<name>` (the upsampled occlusion samples its texture directly) */
function getTextures(d: DefineLookup) {
  const blend = d('dBlendTransparency');
  const occlusion = d('dOcclusionEnable');
  const transparentOcclusion = blend && occlusion && d('dOcclusionIncludeTransparency');
  const transparentGlowLight = blend && d('dGlowLightEnable') && d('dGlowLightTransparent');
  const upsample = d('dOcclusionUpsample');
  return [
    'tColor',
    'tDepthOpaque',
    blend && 'tTransparentColor',
    (transparentOcclusion || transparentGlowLight) && 'tDepthTransparent',
    occlusion && !upsample && 'tSsaoDepth',
    transparentOcclusion && !upsample && 'tSsaoDepthTransparent',
    d('dShadowEnable') && 'tShadows',
    d('dOutlineEnable') && 'tOutlines',
    d('dBloomEnable') && 'tBloom',
    d('dGlowLightEnable') && 'tGlowLight',
    transparentGlowLight && 'tGlowLightTransparent',
  ].filter((t): t is string => !!t);
}

/**
 * The glow light at `coords` (top-left origin) of a pixel at view distance `z`: the four nearest texels of its target
 * (half the size, or the full: then the one) weighted bilinearly and by their distance (alpha: a part of the near to the
 * far plane), so it does not bleed across depth edges
 */
const glow_light_upsample_wgsl = /* wgsl */ `
// within the texels the view's gather drew, from the target's first: the view's size in them rounded up, a multiple of
// half a texel, less a quarter for the rounding of its uv
fn glowLightTexel(tex: texture_2d<f32>, texel: vec2<i32>, bilinear: f32, z: f32) -> vec4<f32> {
    let b = uObject.uBounds;
    let hi = vec2<i32>(ceil((b.zw - b.xy) * uObject.uGlowLightGridSize - 0.25)) - 1;
    let v = textureLoad(tex, clamp(texel, vec2<i32>(0), hi), 0);
    let weight = bilinear / (0.001 + abs(uObject.uNear + v.a * (uObject.uFar - uObject.uNear) - z));
    return vec4<f32>(v.rgb * weight, weight);
}

fn getGlowLight(tex: texture_2d<f32>, coords: vec2<f32>, z: f32) -> vec3<f32> {
    // from the view's first pixel, by the canvas's size in its pixels (\`uGlowLightGridSize\`, the target's rounded up):
    // two pixels exactly, each at the first full-size pixel it covers (the gather's \`uSampleShift\`,
    // \`(scale - 1) / 2\`)
    let shift = (uObject.uGlowLightGridSize / uObject.uTexSize - 1.0) * 0.5;
    let p = (coords - uObject.uBounds.xy) * uObject.uGlowLightGridSize - 0.5 - shift;
    let i = vec2<i32>(floor(p));
    let f = p - floor(p);
    var s = glowLightTexel(tex, i, (1.0 - f.x) * (1.0 - f.y), z);
    s += glowLightTexel(tex, i + vec2<i32>(1, 0), f.x * (1.0 - f.y), z);
    s += glowLightTexel(tex, i + vec2<i32>(0, 1), (1.0 - f.x) * f.y, z);
    s += glowLightTexel(tex, i + vec2<i32>(1, 1), f.x * f.y, z);
    return select(vec3<f32>(0.0), s.rgb / s.a, s.a > 0.0);
}
`;

/**
 * Composes occlusion, shadows, outlines, blended transparency, bloom and the glow light onto the scene color. Depth
 * textures are always available on WebGPU, so the opaque depth is never packed. The texture reads and the outline
 * helper are included by the variant's defines (`WgslProgram.source`).
 */
export const postprocessing_wgsl = (d: DefineLookup) => /* wgsl */ `
${depth_wgsl}
${packing_wgsl}
${quad_vert_wgsl}
${getTextures(d).map(texture_read_wgsl).join('\n')}
${d('dOutlineEnable') ? `${pack_2x4_wgsl}\n${outline_read_wgsl}` : ''}

fn getViewZ(depth: f32) -> f32 {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #else
        return perspectiveDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #endif
}

${d('dGlowLightEnable') ? glow_light_upsample_wgsl : ''}

fn isBackground(depth: f32) -> bool {
    // the far plane (depth is reversed), packed or raw
    return depth == 0.0;
}

fn getFogFactor(depth: f32) -> f32 {
    return smoothstep(uObject.uFogNear, uObject.uFogFar, abs(getViewZ(depth)));
}

fn bloomDecode(x: vec3<f32>) -> vec3<f32> {
    return select(pow(x * 0.9478672986 + vec3<f32>(0.0521327014), vec3<f32>(2.4)), x * 0.0773993808, x <= vec3<f32>(0.04045));
}

// the bloom, blurred in display values, decoded to linear light (uBloomLinear): over the scene (its \`alpha\`) and a
// background composited beneath light added; over one left transparent (\`uBloomTransparent\`) a premultiplied glow,
// its colour decoded and premultiplied again by its cover (the output step's unpremultiply then gives back the display
// value, as without the linear colour space)
fn bloomFromDisplay(c: vec3<f32>, alpha: f32) -> vec3<f32> {
    if (uObject.uBloomLinear == 0u) {
        return c;
    }
    let x = max(c, vec3<f32>(0.0));
    if (uObject.uBloomTransparent == 0u) {
        return bloomDecode(x);
    }
    let a = min(max(x.r, max(x.g, x.b)), 1.0);
    let under = select(vec3<f32>(0.0), bloomDecode(x / max(a, 1e-6)) * a, a > 0.0);
    return mix(under, bloomDecode(x), clamp(alpha, 0.0, 1.0));
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let coords = fragmentUv(in.position, uObject.uTexSize);
    var color = read_tColor(coords);
    let opaqueDepth = read_tDepthOpaque(coords).r;
    let transparentBackground = uObject.uTransparentBackground != 0u;

    #if defined(dBlendTransparency)
        var blendTransparency = true;
        var transparentColor = read_tTransparentColor(coords);
        #if defined(dOcclusionEnable) && defined(dOcclusionIncludeTransparency) || defined(dGlowLightEnable) && defined(dGlowLightTransparent)
            let transparentDepth = unpackRGBAToDepthWithAlpha(read_tDepthTransparent(coords)).x;
        #endif
    #endif

    #if defined(dOcclusionEnable) || defined(dShadowEnable)
        let isOpaqueBackground = isBackground(opaqueDepth);
        let fogFactor = getFogFactor(opaqueDepth);
    #endif

    #if defined(dOcclusionEnable)
        if (!isOpaqueBackground) {
            #if defined(dOcclusionUpsample)
                let occlusionFactor = getSsaoUpsampled(tSsaoDepth, uObject.uOcclusionGridSize, coords + uObject.uOcclusionOffset, getViewZ(opaqueDepth), uObject.uNear, uObject.uFar);
            #else
                let occlusionFactor = unpackSsao(read_tSsaoDepth(coords + uObject.uOcclusionOffset));
            #endif
            if (!transparentBackground) {
                color = vec4<f32>(mix(mix(uObject.uOcclusionColor, uObject.uFogColor, fogFactor), color.rgb, occlusionFactor), color.a);
            } else {
                color = vec4<f32>(mix(uObject.uOcclusionColor * (1.0 - fogFactor), color.rgb, occlusionFactor), color.a);
            }
        }
        #if defined(dBlendTransparency) && defined(dOcclusionIncludeTransparency)
            if (!isBackground(transparentDepth)) {
                let transparentFogFactor = getFogFactor(transparentDepth);
                #if defined(dOcclusionUpsample)
                    let occlusionFactor = getSsaoUpsampled(tSsaoDepthTransparent, uObject.uOcclusionGridSize, coords + uObject.uOcclusionOffset, getViewZ(transparentDepth), uObject.uNear, uObject.uFar);
                #else
                    let occlusionFactor = unpackSsao(read_tSsaoDepthTransparent(coords + uObject.uOcclusionOffset));
                #endif
                transparentColor = vec4<f32>(mix(uObject.uOcclusionColor * (1.0 - transparentFogFactor), transparentColor.rgb, occlusionFactor), transparentColor.a);
            }
        #endif
    #endif

    #if defined(dShadowEnable)
        if (!isOpaqueBackground) {
            let shadow = read_tShadows(coords);
            if (!transparentBackground) {
                color = vec4<f32>(mix(mix(vec3<f32>(0.0), uObject.uFogColor, fogFactor), color.rgb, shadow.a), color.a);
            } else {
                color = vec4<f32>(mix(vec3<f32>(0.0) * (1.0 - fogFactor), color.rgb, shadow.a), color.a);
            }
        }
    #endif

    #if defined(dGlowLightEnable)
        // the light emissive objects cast on the opaque scene (fogged in its pass), not on the background
        if (!isBackground(opaqueDepth)) {
            color = vec4<f32>(color.rgb + getGlowLight(tGlowLight, coords, abs(getViewZ(opaqueDepth))), color.a);
        }
        // and on the transparent front surface, by its coverage (premultiplied), before the blend
        #if defined(dBlendTransparency) && defined(dGlowLightTransparent)
            if (!isBackground(transparentDepth)) {
                let light = getGlowLight(tGlowLightTransparent, coords, abs(getViewZ(transparentDepth)));
                transparentColor = vec4<f32>(transparentColor.rgb + light * transparentColor.a, transparentColor.a);
            }
        #endif
    #endif

    // outline needs to be handled after occlusion and shadow to keep them clean
    #if defined(dOutlineEnable)
        let outline = getOutline(coords);

        if (outline.hasOpaque) {
            let outlineFogFactor = getFogFactor(outline.opaqueDepth);
            if (!transparentBackground) {
                color = vec4<f32>(mix(uObject.uOutlineColor, uObject.uFogColor, outlineFogFactor), color.a);
            } else {
                color = vec4<f32>(mix(uObject.uOutlineColor, vec3<f32>(0.0), outlineFogFactor), 1.0 - outlineFogFactor);
            }
        }

        #if defined(dBlendTransparency)
            if (outline.hasTransparent) {
                if (outline.hasOpaque && outline.opaqueDepth > outline.transparentDepth) {
                    blendTransparency = false;
                } else {
                    let finalOutlineAlpha = clamp(outline.alpha * 2.0, 0.0, 1.0);
                    let outlineFogFactor = getFogFactor(outline.transparentDepth);
                    let finalAlpha = max(transparentColor.a, finalOutlineAlpha * (1.0 - outlineFogFactor));
                    transparentColor = vec4<f32>(uObject.uOutlineColor * finalAlpha, finalAlpha);
                }
            }
        #endif
    #endif

    #if defined(dBlendTransparency)
        let alpha = transparentColor.a;
        // splats that add light have color without alpha
        if (blendTransparency && any(transparentColor != vec4<f32>(0.0))) {
            color = transparentColor + color * (1.0 - alpha);
        }
    #endif

    #if defined(dBloomEnable)
        let bloomDisplay = read_tBloom(coords);
        // the glow's cover of the background by its display value (as in display, whatever the colour space)
        let bloomCover = max(bloomDisplay.r, max(bloomDisplay.g, bloomDisplay.b));
        let bloom = vec4<f32>(bloomFromDisplay(bloomDisplay.rgb, color.a), 0.0);
        // additive glow over geometry and background alike; alpha just covers the premultiplied rgb
        color = vec4<f32>(color.rgb + bloom.rgb, min(max(max(color.a, bloomCover), max(color.r + bloom.r, max(color.g + bloom.g, color.b + bloom.b))), 1.0));
    #endif

    return color;
}
`;
