/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { common } from './chunks/common.glsl.js';
import { common_frag_params } from './chunks/common-frag-params.glsl.js';
import { color_frag_params } from './chunks/color-frag-params.glsl.js';
import { common_clip } from './chunks/common-clip.glsl.js';
import { fade_lod } from './chunks/fade-lod.glsl.js';
import { assign_material_color } from './chunks/assign-material-color.glsl.js';
import { check_transparency } from './chunks/check-transparency.glsl.js';
import { check_picking_alpha } from './chunks/check-picking-alpha.glsl.js';
import { apply_marking } from './chunks/apply-marking.glsl.js';
import { apply_marker_color } from './chunks/apply-marker-color.glsl.js';
import { apply_fog } from './chunks/apply-fog.glsl.js';
import { wboit_write } from './chunks/wboit-write.glsl.js';
import { dpoit_write } from './chunks/dpoit-write.glsl.js';

export const gaussianSplats_frag = `
precision highp float;
precision highp int;

${common}
#if defined(dColorType_direct)
    // SOG's base color, decoded in the vertex stage (\`vColor\`)
    #define dColorType_varying
#endif
${common_frag_params}
${color_frag_params}
${common_clip}

#if defined(dSplatLight) && (defined(dRenderVariant_color) || defined(dRenderVariant_pick))
    #define dLightRay
#endif

/** the fragment's offset from the center in standard deviations along the 2D Gaussian's axes */
varying vec2 vQuad;
varying float vSplatOpacity;
varying vec3 vSplatSh;
#if defined(dLightRay)
    varying vec4 vSplatLight;
    varying vec4 vSplatRay;

    /** the standard normal's integral up to \`x\` (Abramowitz and Stegun 7.1.25, within 1.3e-5) */
    float normalShare(const in float x) {
        float z = abs(x) * 0.7071067811865476;
        float t = 1.0 / (1.0 + 0.47047 * z);
        float tail = 0.5 * t * (0.3480242 + t * (-0.0958798 + t * 0.7478556)) * exp(-z * z);
        return x < 0.0 ? tail : 1.0 - tail;
    }

    /** the share of the splat's light along the ray that is seen: between the near plane and \`depth\`, not clipped */
    float lightShare(const in float depth) {
        // in standard deviations from the brightest point, away from the viewer
        float front = (vViewPosition.z + uNear) / vSplatRay.w;
        float back = (vViewPosition.z - depth) / vSplatRay.w;
        #if defined(dClipVariant_pixel) && defined(dClipObjects)
            // the clip objects' intervals on four either way: outside it is as at the end
            vec3 pFront = (vModelPosition - 4.0 * vSplatRay.xyz) / uModelScale;
            vec3 pBack = (vModelPosition + 4.0 * vSplatRay.xyz) / uModelScale;
            // what is kept, and what is cut out of it: exact for one object within the ray, for several that overlap
            // there as if they did not
            float cut = 0.0;
            for (int i = 0; i < uClipObjectCount; ++i) {
                if (clipIgnored(i)) continue;
                vec2 iv = clipObjectInterval(uClipObjectFrame[i], uClipObjectShape[i], pFront, pBack);
                bool inverted = clipInverted(uClipObjectShape[i]);
                if (iv.x >= iv.y) {
                    if (inverted) return 0.0;
                    continue;
                }
                float a = iv.x <= 0.0 ? -1e6 : iv.x * 8.0 - 4.0;
                float b = iv.y >= 1.0 ? 1e6 : iv.y * 8.0 - 4.0;
                if (inverted) {
                    front = max(front, a);
                    back = min(back, b);
                } else if (a <= front) {
                    front = max(front, b);
                } else if (b >= back) {
                    back = min(back, a);
                } else {
                    cut += normalShare(b) - normalShare(a);
                }
            }
            return max(normalShare(back) - normalShare(front) - cut, 0.0);
        #else
            return max(normalShare(back) - normalShare(front), 0.0);
        #endif
    }
#endif

void main(){
    ${fade_lod}
    // pixel clipping in the vertex stage: a splat tested at its center

    float fragmentDepth = gl_FragCoord.z;
    ${assign_material_color}
    #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
        // the view-dependent color over the base color, not below 0 (as 3D Gaussian splatting clamps)
        #ifdef dLinearColor
            // the view-dependent color is in display values: added to the base color there, the sum decoded
            material.rgb = sRGBToLinear(vec4(max(linearTosRGB(material).rgb + vSplatSh, 0.0), 1.0)).rgb;
        #else
            material.rgb = max(material.rgb + vSplatSh, 0.0);
        #endif
    #endif

    float falloff = exp(-0.5 * dot(vQuad, vQuad));
    #if defined(dLightRay) && defined(dRenderVariant_color)
        // the light, blended one onto another whatever the order; the object's opacity and transparency a factor, its
        // colors none (its channel's). Behind an opaque surface as much of it as lies in front of that
        float surface = depthToViewZ(uIsOrtho, getDepth(gl_FragCoord.xy / uDrawingBufferSize), uNear, uFar);
        gl_FragColor = vSplatLight * (falloff * material.a * lightShare(surface));
        return;
    #endif

    #if defined(dLightRay) && defined(dRenderVariant_pick)
        // the brightest on the ray, by a depth under any surface's (1e-10, a float's to the last bit): where nothing
        // solid is. At the depth of its brightest point, within two standard deviations of its center on screen
        vec4 lights = vSplatLight * (falloff * uAlpha * lightShare(-uFar));
        float light = max(max(lights.x, lights.y), max(lights.z, lights.w));
        if (falloff < 0.1353 || light < 0.0001) discard;
        fragmentDepth = calcDepth(vViewPosition);
        #if __VERSION__ == 100
            discard;
        #else
            gl_FragDepthEXT = 1e-10 * light / (1.0 + light);
            #ifdef requiredDrawBuffers
                gl_FragColor = vObject;
                gl_FragData[1] = vInstance;
                gl_FragData[2] = vGroup;
                gl_FragData[3] = packDepthToRGBA(fragmentDepth);
            #endif
            return;
        #endif
    #endif

    // the Gaussian's falloff times the splat's opacity, in every variant (picked where it is seen); light has none
    #if defined(dSplatLight)
        float coverage = falloff;
    #else
        float coverage = falloff * vSplatOpacity;
        if (coverage < uSplatAlphaCutoff) discard;
    #endif
    #if !defined(dRenderVariant_pick)
        // the pick variant has no material (it writes ids)
        material.a *= coverage;
    #endif
    #if defined(dRenderVariant_pick) || defined(dRenderVariant_marking)
        // picked and outlined where at least as opaque as the picking threshold: not by the faint tails of splats in
        // front of what is seen
        if (coverage < uPickingAlphaThreshold) discard;
    #endif

    ${check_transparency}

    #if defined(dRenderVariant_pick)
        ${check_picking_alpha}
        #ifdef requiredDrawBuffers
            gl_FragColor = vObject;
            gl_FragData[1] = vInstance;
            gl_FragData[2] = vGroup;
            gl_FragData[3] = packDepthToRGBA(fragmentDepth);
        #else
            gl_FragColor = vColor;
        #endif
    #elif defined(dRenderVariant_depth)
        gl_FragColor = material;
    #elif defined(dRenderVariant_marking)
        ${apply_marking}
        gl_FragColor = material;
    #elif defined(dRenderVariant_emissive)
        gl_FragColor = material;
    #elif defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
        gl_FragColor = material;
        ${apply_marker_color}

        #if defined(dRenderVariant_color)
            ${apply_fog}
            ${wboit_write}
            ${dpoit_write}
        #elif defined(dRenderVariant_tracing)
            // the lit color at most 1, as an 8-bit input stores it, and what it emits (its strength the normal's alpha)
            gl_FragColor = vec4(clamp(gl_FragColor.rgb, 0.0, 1.0 + emissive), 1.0);
            gl_FragData[1] = packNormalToRGBA(normalize(vViewPosition), emissive);
            gl_FragData[2] = vec4(material.rgb, uDensity);
        #endif
    #endif
}
`;
