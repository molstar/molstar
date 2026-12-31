/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { common } from './chunks/common.glsl.js';
import { common_frag_params } from './chunks/common-frag-params.glsl.js';
import { color_frag_params } from './chunks/color-frag-params.glsl.js';
import { light_frag_params } from './chunks/light-frag-params.glsl.js';
import { round_normal_change } from './chunks/environment-light.glsl.js';
import { common_clip } from './chunks/common-clip.glsl.js';
import { fade_level, fade_lod_instance, lod_instance_varying } from './chunks/fade-lod.glsl.js';
import { clip_pixel } from './chunks/clip-pixel.glsl.js';
import { assign_material_color } from './chunks/assign-material-color.glsl.js';
import { check_transparency } from './chunks/check-transparency.glsl.js';
import { check_picking_alpha } from './chunks/check-picking-alpha.glsl.js';
import { apply_marking } from './chunks/apply-marking.glsl.js';
import { apply_interior_color } from './chunks/apply-interior-color.glsl.js';
import { apply_light_color } from './chunks/apply-light-color.glsl.js';
import { apply_marker_color } from './chunks/apply-marker-color.glsl.js';
import { apply_fog } from './chunks/apply-fog.glsl.js';
import { wboit_write } from './chunks/wboit-write.glsl.js';
import { dpoit_write } from './chunks/dpoit-write.glsl.js';
import { apply_occlusion } from './chunks/apply-occlusion.glsl.js';

export const spheres_frag = `
precision highp float;
precision highp int;

${common}
${common_frag_params}
${color_frag_params}
${light_frag_params}
${common_clip}

// the sphere's view-space center (negated) and radius, the same at every corner: one flat varying
#if __VERSION__ == 100
    varying vec4 vSphere;
#else
    flat in vec4 vSphere;
#endif
varying vec3 vPoint;
// a band's side dithered (\`lodFade\`, \`fade_level\`)
#if __VERSION__ == 100
    varying float vLevelFade;
#else
    flat in float vLevelFade;
#endif
${lod_instance_varying('in')}

#if !defined(dClipPrimitive) && defined(dClipVariant_pixel) && defined(dClipObjects)
    #define dClipSphere
#endif
#if defined(dClipSphere)
    // 1 where the clip objects may cut the sphere (\`clipSphereClass\`): the clip tests skipped if 0
    #if __VERSION__ == 100
        varying float vClipSome;
    #else
        flat in float vClipSome;
    #endif
#endif

#ifdef dSolidInterior
    const bool solidInterior = true;
#else
    const bool solidInterior = false;
#endif

bool isCap = false;

bool SphereImpostor(out vec3 modelPos, out vec3 cameraPos, out vec3 cameraNormal, out bool interior, out float fragmentDepth){
    vec3 cameraSpherePos = -vSphere.xyz;

    vec3 rayOrigin = mix(vec3(0.0, 0.0, 0.0), vPoint, uIsOrtho);
    vec3 rayDirection = mix(normalize(vPoint), vec3(0.0, 0.0, 1.0), uIsOrtho);
    vec3 cameraSphereDir = mix(cameraSpherePos, rayOrigin - cameraSpherePos, uIsOrtho);

    float B = dot(rayDirection, cameraSphereDir);
    // from the ray's distance to the center: \`B * B - dot(cameraSphereDir, cameraSphereDir)\` is rounding alone far from
    // the camera, where it is far larger than the radius squared
    vec3 toRay = cameraSphereDir - rayDirection * B;
    float det = vSphere.w * vSphere.w - dot(toRay, toRay);

    if (det < 0.0) return false;

    float sqrtDet = sqrt(det);
    float posT = mix(B + sqrtDet, B - sqrtDet, uIsOrtho);
    float negT = mix(B - sqrtDet, B + sqrtDet, uIsOrtho);

    #if defined(dRenderVariant_depth)
        if (uDepthBack) {
            // back-depth pass wants the farthest point that is not clipped
            cameraPos = rayDirection * posT + rayOrigin;
            modelPos = (uInvView * vec4(cameraPos, 1.0)).xyz;
            cameraNormal = -normalize(cameraPos - cameraSpherePos);
            interior = true;
            #if defined(dSolidInterior) && defined(dClipSphere)
            if (vClipSome > 0.5) {
                vec3 frontModelPos = (uInvView * vec4(rayDirection * negT + rayOrigin, 1.0)).xyz;
                float s = clipExit(modelPos / uModelScale, frontModelPos / uModelScale, 0.0);
                if (s < 0.0) return false;
                if (s > 0.0) {
                    cameraPos = rayDirection * mix(posT, negT, s) + rayOrigin;
                    modelPos = (uInvView * vec4(cameraPos, 1.0)).xyz;
                    cameraNormal = -normalize(clipNormal(modelPos / uModelScale) * mat3(uInvView));
                    isCap = true;
                }
            }
            #endif
            fragmentDepth = calcDepth(cameraPos);
            // depth is reversed: in front of the near plane above 1
            return fragmentDepth < 1.0;
        }
    #endif

    cameraPos = rayDirection * negT + rayOrigin;
    modelPos = (uInvView * vec4(cameraPos, 1.0)).xyz;
    fragmentDepth = calcDepth(cameraPos);
    float frontDepth = fragmentDepth;
    vec3 frontModelPos = modelPos;

    bool objectClipped = false;

    #if defined(dClipSphere)
        if (vClipSome > 0.5 && clipTest(modelPos / uModelScale)) {
            objectClipped = true;
            fragmentDepth = 2.0;
        }
    #endif

    if (fragmentDepth < 1.0) {
        cameraNormal = normalize(cameraPos - cameraSpherePos);
        interior = false;
        return true;
    } else if (uDoubleSided || solidInterior) {
        cameraPos = rayDirection * posT + rayOrigin;
        modelPos = (uInvView * vec4(cameraPos, 1.0)).xyz;
        fragmentDepth = calcDepth(cameraPos);
        cameraNormal = -normalize(cameraPos - cameraSpherePos);
        interior = true;
        if (fragmentDepth < 1.0) {
            #ifdef dSolidInterior
                float nearT = - (uNear + rayOrigin.z) / rayDirection.z;
                float sNear = frontDepth < 1.0 ? 0.0 : clamp((nearT - negT) / (posT - negT), 0.0, 1.0);
                #if defined(dClipSphere)
                    float sCap = vClipSome > 0.5 ? clipExit(frontModelPos / uModelScale, modelPos / uModelScale, sNear) : sNear;
                    if (sCap < 0.0) return false;
                #else
                    float sCap = sNear;
                #endif
                if (sCap == sNear && frontDepth >= 1.0) {
                    fragmentDepth = 1.0 - (0.0000001 / vSphere.w);
                    cameraNormal = -mix(normalize(vPoint), vec3(0.0, 0.0, -1.0), uIsOrtho);
                    cameraPos = rayDirection * nearT + rayOrigin;
                    modelPos = (uInvView * vec4(cameraPos, 1.0)).xyz;
                }
                #if defined(dClipSphere)
                    else {
                        cameraPos = rayDirection * mix(negT, posT, sCap) + rayOrigin;
                        modelPos = (uInvView * vec4(cameraPos, 1.0)).xyz;
                        fragmentDepth = calcDepth(cameraPos) - (0.0000001 / vSphere.w);
                        cameraNormal = -normalize(clipNormal(modelPos / uModelScale) * mat3(uInvView));
                        isCap = true;
                    }
                #endif
            #endif
            return true;
        }
    }

    return false;
}

void main(void){
    vec3 cameraNormal;
    float fragmentDepth;

    #ifdef dApproximate
        vec3 pointDir = -vSphere.xyz - vPoint;
        if (dot(pointDir, pointDir) > vSphere.w * vSphere.w) discard;
        vec3 vViewPosition = -vSphere.xyz;
        fragmentDepth = gl_FragCoord.z;
        #if !defined(dIgnoreLight) || defined(dXrayShaded) || defined(dRenderVariant_tracing)
            pointDir.z -= cos(length(pointDir)) * vSphere.w * 0.5;
            cameraNormal = -normalize(pointDir);
        #endif
        interior = false;
    #else
        vec3 modelPos;
        vec3 cameraPos;
        bool hit = SphereImpostor(modelPos, cameraPos, cameraNormal, interior, fragmentDepth);
        if (!hit) discard;

        if (fragmentDepth < 0.0) discard;
        if (fragmentDepth > 1.0) discard;

        #if defined(dRenderVariant_emissive)
            gl_FragDepthEXT = emissiveDepth(fragmentDepth, interior);
        #else
            gl_FragDepthEXT = fragmentDepth;
        #endif

        vec3 vModelPosition = modelPos;
        vec3 vViewPosition = cameraPos;
    #endif

    ${fade_lod_instance}
    ${fade_level}
    #if defined(dClipSphere)
        if (!isCap && vClipSome > 0.5) {
            ${clip_pixel}
        }
    #endif

    #ifdef dNeedsNormal
        vec3 normal = -cameraNormal;
        ${round_normal_change('vSphere.w')}
    #endif

    ${assign_material_color}

    #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_marking)
        #if defined(dRenderVariant_marking)
        if (material.a < 1.0 && uAlphaThickness > 0.0) {
        #else
        if (uRenderMask == MaskTransparent && uAlphaThickness > 0.0) {
        #endif
            material.a *= min(1.0, vSphere.w / (uAlphaThickness * uModelScale));
        }
    #endif

    ${apply_occlusion}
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
        ${apply_interior_color}
        ${apply_light_color}
        ${apply_marker_color}

        #if defined(dRenderVariant_color)
            ${apply_fog}
            ${wboit_write}
            ${dpoit_write}
        #elif defined(dRenderVariant_tracing)
            // the lit color at most 1, as an 8-bit input stores it, and what it emits (its strength the normal's alpha)
            gl_FragColor = vec4(clamp(gl_FragColor.rgb, 0.0, 1.0 + emissive), ambientPart);
            gl_FragData[1] = packNormalToRGBA(normal, emissive);
            gl_FragData[2] = vec4(material.rgb, uDensity);
        #endif
    #endif
}
`;
