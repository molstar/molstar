/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { common } from './chunks/common.glsl.js';

export const postprocessing_frag = `
precision highp float;
precision highp int;

${common}

float getViewZ(const in float depth) {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uNear, uFar);
    #else
        return perspectiveDepthToViewZ(depth, uNear, uFar);
    #endif
}

float getDepthOpaque(const in vec2 coords) {
    #ifdef depthTextureSupport
        return texture2D(tDepthOpaque, coords).r;
    #else
        return unpackRGBAToDepth(texture2D(tDepthOpaque, coords));
    #endif
}

float getDepthTransparent(const in vec2 coords) {
    return unpackRGBAToDepthWithAlpha(texture2D(tDepthTransparent, coords)).x;
}

// depth is reversed: the background (far plane) at 0, exact also when packed; nearer is greater
bool isBackground(const in float depth) {
    return depth == 0.0;
}

// the radius a uniform (\`uOutlineRadius\`: it follows the frame's height), the loops' bound a constant (WebGL1:
// \`MaxOutlineRadius\`, the passes' params)
const int MaxOutlineRadius = 16;
void getOutline(const in vec2 coords, out bool hasOpaque, out bool hasTransparent, out float opaqueDepth, out float transparentDepth, out float alpha) {
    vec2 invTexSize = 1.0 / uTexSize;

    hasOpaque = false;
    hasTransparent = false;
    opaqueDepth = 0.0;
    transparentDepth = 0.0;
    alpha = 0.0;
    int r = uOutlineRadius;
    int squaredRadius = r * r;
    for (int iy = 0; iy <= 2 * MaxOutlineRadius; iy++) {
        if (iy > 2 * r) break;
        int y = iy - r;
        for (int ix = 0; ix <= 2 * MaxOutlineRadius; ix++) {
            if (ix > 2 * r) break;
            int x = ix - r;
            if (x * x + y * y > squaredRadius) {
                continue;
            }

            // within the view's rectangle (\`uBounds\`, inset by half a texel): no outline of another view sharing the
            // target (a stereo eye) widened into this one
            vec2 sampleCoords = clamp(coords + vec2(float(x), float(y)) * invTexSize, uBounds.xy + 0.5 * invTexSize, uBounds.zw - 0.5 * invTexSize);

            vec4 sampleOutlineCombined = texture2D(tOutlines, sampleCoords);
            float sampleOpaqueDepth = unpackRGToUnitInterval(sampleOutlineCombined.gb);
            float sampleTransparentDepth = sampleOutlineCombined.a;
            vec2 sampleFlagWithAlpha = unpack2x4(sampleOutlineCombined.r);

            float sampleFlag = sampleFlagWithAlpha.x;
            float sampleAlpha = clamp(sampleFlagWithAlpha.y * 0.5, 0.01, 1.0);

            if ((sampleFlag > 0.20 && sampleFlag < 0.30) || (sampleFlag > 0.70 && sampleFlag < 0.80)) { // transparent || both
                if (sampleOpaqueDepth > opaqueDepth) {
                    hasOpaque = true;
                    opaqueDepth = sampleOpaqueDepth;
                }
            }

            if ((((sampleFlag > 0.45 && sampleFlag < 0.55) || (sampleFlag > 0.70 && sampleFlag < 0.80))) && sampleTransparentDepth > transparentDepth) { // transparent || both
                hasTransparent = true;
                transparentDepth = sampleTransparentDepth;
                alpha = sampleAlpha;
            }
        }
    }
}

// occlusion at \`coords\` of a pixel at view z \`viewZ\`, depth-aware upsampled from a lower SSAO resolution
float getSsao(vec2 coords, float viewZ) {
    #ifdef dOcclusionUpsample
        return getSsaoUpsampled(tSsaoDepth, uOcclusionGridSize, uOcclusionTexSize, coords, viewZ, uNear, uFar);
    #else
        return unpackSsao(texture2D(tSsaoDepth, coords));
    #endif
}

float getSsaoTransparent(vec2 coords, float viewZ) {
    #ifdef dOcclusionUpsample
        return getSsaoUpsampled(tSsaoDepthTransparent, uOcclusionGridSize, uOcclusionTexSize, coords, viewZ, uNear, uFar);
    #else
        return unpackSsao(texture2D(tSsaoDepthTransparent, coords));
    #endif
}

#ifdef dGlowLightEnable
    // one texel of the glow light for \`getGlowLight\`: its light times its weight, the weight added to \`weightSum\`;
    // within the texels the view's gather drew, from the target's first: the view's size in them rounded up, a multiple
    // of half a texel, less a quarter for the rounding of its uv
    vec3 glowLightTexel(const in sampler2D tex, vec2 texel, const in float bilinear, const in float z, inout float weightSum) {
        vec2 hi = ceil((uBounds.zw - uBounds.xy) * uGlowLightGridSize - 0.25) - 1.0;
        texel = clamp(texel, vec2(0.0), hi);
        vec4 v = texture2D(tex, (texel + 0.5) / uGlowLightTexSize);
        float weight = bilinear / (0.001 + abs(uNear + v.a * (uFar - uNear) - z));
        weightSum += weight;
        return v.rgb * weight;
    }

    // the glow light at \`coords\` of a pixel at view distance \`z\`: the four nearest texels of its target (half the
    // size, or the full: then the one) weighted bilinearly and by their distance, so it does not bleed across depth edges
    vec3 getGlowLight(const in sampler2D tex, const in vec2 coords, const in float z) {
        // from the view's first pixel, by the canvas's size in its pixels (\`uGlowLightGridSize\`, the target's rounded
        // up): two pixels exactly, each at the first full-size pixel it covers (the gather's \`uSampleShift\`,
        // \`(scale - 1) / 2\`)
        vec2 shift = (uGlowLightGridSize / uTexSize - 1.0) * 0.5;
        vec2 p = (coords - uBounds.xy) * uGlowLightGridSize - 0.5 - shift;
        vec2 i = floor(p);
        vec2 f = p - i;
        float weightSum = 0.0;
        vec3 sum = glowLightTexel(tex, i, (1.0 - f.x) * (1.0 - f.y), z, weightSum);
        sum += glowLightTexel(tex, i + vec2(1.0, 0.0), f.x * (1.0 - f.y), z, weightSum);
        sum += glowLightTexel(tex, i + vec2(0.0, 1.0), (1.0 - f.x) * f.y, z, weightSum);
        sum += glowLightTexel(tex, i + vec2(1.0, 1.0), f.x * f.y, z, weightSum);
        return weightSum > 0.0 ? sum / weightSum : vec3(0.0);
    }
#endif

void main(void) {
    vec2 coords = gl_FragCoord.xy / uTexSize;
    vec4 color = texture2D(tColor, coords);

    float opaqueDepth = getDepthOpaque(coords);
    float transparentDepth = 0.0;
    #ifdef dBlendTransparency
        bool blendTransparency = true;
        vec4 transparentColor = texture2D(tTransparentColor, coords);

        #if defined(dOutlineEnable) || defined(dOcclusionEnable) && defined(dOcclusionIncludeTransparency) || defined(dGlowLightTransparent)
            transparentDepth = getDepthTransparent(coords);
        #endif
    #endif

    #if defined(dOcclusionEnable) || defined(dShadowEnable)
        bool isOpaqueBackground = isBackground(opaqueDepth);
        float viewDist = abs(getViewZ(opaqueDepth));
        float fogFactor = smoothstep(uFogNear, uFogFar, viewDist);
    #endif

    #if defined(dOcclusionEnable)
        if (!isOpaqueBackground) {
            float occlusionFactor = getSsao(coords + uOcclusionOffset, getViewZ(opaqueDepth));

            if (!uTransparentBackground) {
                color.rgb = mix(mix(uOcclusionColor, uFogColor, fogFactor), color.rgb, occlusionFactor);
            } else {
                color.rgb = mix(uOcclusionColor * (1.0 - fogFactor), color.rgb, occlusionFactor);
            }
        }
        #if defined(dBlendTransparency) && defined(dOcclusionIncludeTransparency)
            if (!isBackground(transparentDepth)) {
                float viewDist = abs(getViewZ(transparentDepth));
                float fogFactor = smoothstep(uFogNear, uFogFar, viewDist);
                float occlusionFactor = getSsaoTransparent(coords + uOcclusionOffset, getViewZ(transparentDepth));
                transparentColor.rgb = mix(uOcclusionColor * (1.0 - fogFactor), transparentColor.rgb, occlusionFactor);
            }
        #endif
    #endif

    #ifdef dShadowEnable
        if (!isOpaqueBackground) {
            vec4 shadow = texture2D(tShadows, coords);
            if (!uTransparentBackground) {
                color.rgb = mix(mix(vec3(0), uFogColor, fogFactor), color.rgb, shadow.a);
            } else {
                color.rgb = mix(vec3(0) * (1.0 - fogFactor), color.rgb, shadow.a);
            }
        }
    #endif

    #ifdef dGlowLightEnable
        // the light emissive objects cast on the opaque scene (fogged in its pass), not on the background
        if (!isBackground(opaqueDepth)) color.rgb += getGlowLight(tGlowLight, coords, abs(getViewZ(opaqueDepth)));
        // and on the transparent front surface, by its coverage (premultiplied), before the blend
        #if defined(dBlendTransparency) && defined(dGlowLightTransparent)
            if (!isBackground(transparentDepth)) {
                transparentColor.rgb += getGlowLight(tGlowLightTransparent, coords, abs(getViewZ(transparentDepth))) * transparentColor.a;
            }
        #endif
    #endif

    // outline needs to be handled after occlusion and shadow to keep them clean
    #ifdef dOutlineEnable
        bool hasOpaque;
        bool hasTransparent;
        float outlineOpaqueDepth;
        float outlineTransparentDepth;
        float outlineAlpha;
        getOutline(coords, hasOpaque, hasTransparent, outlineOpaqueDepth, outlineTransparentDepth, outlineAlpha);

        if (hasOpaque) {
            float viewDist = abs(getViewZ(outlineOpaqueDepth));
            float fogFactor = smoothstep(uFogNear, uFogFar, viewDist);
            if (!uTransparentBackground) {
                color.rgb = mix(uOutlineColor, uFogColor, fogFactor);
            } else {
                color.a = 1.0 - fogFactor;
                color.rgb = mix(uOutlineColor, vec3(0.0), fogFactor);
            }
        }

        #ifdef dBlendTransparency
            if (hasTransparent) {
                if (hasOpaque && outlineOpaqueDepth > outlineTransparentDepth) {
                    blendTransparency = false;
                } else {
                    float finalOutlineAlpha = clamp(outlineAlpha * 2.0, 0.0, 1.0);
                    float viewDist = abs(getViewZ(outlineTransparentDepth));
                    float fogFactor = smoothstep(uFogNear, uFogFar, viewDist);
                    float finalAlpha = max(transparentColor.a, finalOutlineAlpha * (1.0 - fogFactor));
                    transparentColor.a = finalAlpha;
                    transparentColor.rgb = uOutlineColor * finalAlpha;
                }
            }
        #endif
    #endif

    #ifdef dBlendTransparency
        if (blendTransparency) {
            float alpha = transparentColor.a;
            // splats that add light have color without alpha
            if (transparentColor != vec4(0.0)) {
                // blending
                color = transparentColor + color * (1.0 - alpha);
            }
        }
    #endif

    #ifdef dBloomEnable
        vec4 bloom = texture2D(tBloom, coords);
        // the glow's cover of the background by its display value (as in display, whatever the colour space)
        float bloomCover = max(bloom.r, max(bloom.g, bloom.b));
        // blurred in display values in linear light: decoded to light over the scene and a background composited
        // beneath; over one left transparent (\`uBloomTransparent\`) a premultiplied glow, its colour decoded and
        // premultiplied again by its cover (the output step's unpremultiply then gives back the display value, as
        // without the linear colour space)
        if (uBloomLinear) {
            vec3 v = max(bloom.rgb, 0.0);
            vec3 over = sRGBToLinear(vec4(v, 1.0)).rgb;
            float a = min(bloomCover, 1.0);
            vec3 under = a > 0.0 ? sRGBToLinear(vec4(v / a, 1.0)).rgb * a : vec3(0.0);
            bloom.rgb = uBloomTransparent ? mix(under, over, clamp(color.a, 0.0, 1.0)) : over;
        }
        // additive glow over geometry and background alike; alpha just covers the premultiplied rgb
        color.rgb += bloom.rgb;
        color.a = min(max(max(color.a, bloomCover), max(color.r, max(color.g, color.b))), 1.0);
    #endif

    gl_FragColor = color;
}
`;
