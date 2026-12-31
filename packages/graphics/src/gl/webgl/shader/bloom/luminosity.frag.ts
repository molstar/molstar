/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { common } from '../chunks/common.glsl.js';

export const luminosity_frag = `
precision highp float;
precision highp int;

${common}

float getDepthOpaque(const in vec2 coords) {
    #ifdef depthTextureSupport
        return texture2D(tDepthOpaque, coords).r;
    #else
        return unpackRGBAToDepth(texture2D(tDepthOpaque, coords));
    #endif
}

float getDepth(const in vec2 coords) {
    #ifdef dBlendTransparency
        return max(getDepthOpaque(coords), unpackRGBAToDepthWithAlpha(texture2D(tDepthTransparent, coords)).x);
    #else
        return getDepthOpaque(coords);
    #endif
}

// linear light to sRGB, the colour without its alpha (uDisplayValues: bloom in display values)
vec4 toDisplay(const in vec4 c) {
    if (!uDisplayValues) return c;
    vec3 s = max(c.a > 0.0 ? c.rgb / c.a : c.rgb, 0.0);
    vec3 e = linearTosRGB(vec4(s, 1.0)).rgb;
    return vec4(c.a > 0.0 ? e * c.a : e, c.a);
}

bool isBackground(const in float depth) {
    // the far plane (depth is reversed), packed or raw
    return depth == 0.0;
}

void main(void) {
    vec2 coords = gl_FragCoord.xy * uTexSizeInv;
    vec4 opaqueTexel = texture2D(tColorOpaque, coords);
    #ifdef dBlendTransparency
        vec4 transparentTexel = texture2D(tColorTransparent, coords);
    #else
        vec4 transparentTexel = vec4(0.0);
    #endif
    // fog illumination's un-fogged opaque seed by the opaque depth, matching standard's per-layer fog; it is opaque, its
    // alpha says how it is lit (\`ambientPart\`)
    if (!uOpaqueFogged) {
        float opaqueDepth = getDepthOpaque(coords);
        opaqueTexel.rgb *= 1.0 - smoothstep(uFogNear, uFogFar, abs(depthToViewZ(uIsOrtho, opaqueDepth, uNear, uFar)));
        if (!isBackground(opaqueDepth)) opaqueTexel.a = 1.0;
    }
    // PMA OVER composite, matches postprocessing's final transparency blend.
    vec4 texel = toDisplay(transparentTexel + opaqueTexel * (1.0 - transparentTexel.a));
    float emissive = texture2D(tEmissive, coords).a;
    float depth = getDepth(coords);

    if (isBackground(depth)) {
        gl_FragColor = vec4(0.0, 0.0, 0.0, 0.0);
        return;
    }

    #if defined(dMode_luminosity)
        // the threshold with a soft knee (\`uKnee\`, a part of the threshold): the part above it, a quadratic ramp into
        // it from below
        float l = dot(texel.rgb, vec3(0.2126, 0.7152, 0.0722));
        float k = uLuminosityThreshold * uKnee;
        float soft = clamp(l - uLuminosityThreshold + k, 0.0, 2.0 * k);
        soft = soft * soft / (4.0 * k + 1e-5);
        gl_FragColor = texel * (max(l - uLuminosityThreshold, soft) / max(l, 1e-5));
    #elif defined(dMode_emissive)
        // the prepass already holds the fogged emissive color, free of lighting/exposure
        gl_FragColor = toDisplay(texture2D(tEmissive, coords));
    #endif
}
`;
