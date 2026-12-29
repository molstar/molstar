/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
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
import { fade_lod_instance, lod_instance_varying } from './chunks/fade-lod.glsl.js';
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

export const cylinders_frag = `
precision highp float;
precision highp int;

// the cylinder's start and size, end and cap, the same at every corner of its quad: two flat varyings
#if __VERSION__ == 100
    varying vec4 vCylinderStart;
    varying vec4 vCylinderEnd;
#else
    flat in vec4 vCylinderStart;
    flat in vec4 vCylinderEnd;
#endif
${lod_instance_varying('in')}

${common}
${common_frag_params}
${color_frag_params}
${light_frag_params}
${common_clip}

// a stick between two balls: its half at the end of the color of the end's own group
// (a texture's color is \`varying\` here, a define of \`common\`)
#if defined(dSecondGroup) && defined(dColorType_varying) && !defined(dUsePalette) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive))
    #define dEndColor
    #if __VERSION__ == 100
        varying vec3 vEndColor;
    #else
        flat in vec3 vEndColor;
    #endif
#endif

// colors mixed along the axis: by where the cylinder is hit
#if defined(dDualColor) && !defined(dSecondGroup) && defined(dColorType_varying) && !defined(dUsePalette) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive))
    #define dAxisColor
    #if __VERSION__ == 100
        varying vec3 vEndColor;
    #else
        flat in vec3 vEndColor;
    #endif
#endif
#if defined(dClipVariant_pixel) && defined(dClipObjects)
    // 1 where the clip objects may cut the cylinder (\`clipSphereClass\` of its bounding sphere): its clip tests skipped if 0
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

#ifdef dSolidInterior
    bool solidInteriorCap(
        in vec3 rayOrigin, in vec3 rayDir, in float frontT, in float t,
        in float frontDepth, in bool objectClipped, in vec3 frontModelPosition,
        inout vec3 cameraNormal, inout vec3 modelPosition, inout vec3 viewPosition, inout float fragmentDepth
    ){
        vec3 cameraRayOrigin = (uView * vec4(rayOrigin, 1.0)).xyz;
        vec3 cameraRayDir = (uView * vec4(rayDir, 0.0)).xyz;
        float nearT = - (uNear + cameraRayOrigin.z) / cameraRayDir.z;
        float sNear = frontDepth < 1.0 ? 0.0 : clamp((nearT - frontT) / (t - frontT), 0.0, 1.0);
        #if defined(dClipVariant_pixel) && defined(dClipObjects)
            float sCap = vClipSome > 0.5 && (objectClipped || frontDepth >= 1.0) ? clipExit(frontModelPosition / uModelScale, modelPosition / uModelScale, sNear) : sNear;
            if (sCap < 0.0) return false;
        #else
            float sCap = sNear;
        #endif
        if (sCap == sNear && frontDepth >= 1.0) {
            fragmentDepth = 1.0 - (0.0000002 / vCylinderStart.w);
            cameraNormal = -rayDir;
            viewPosition = cameraRayOrigin + nearT * cameraRayDir;
            modelPosition = (uInvView * vec4(viewPosition, 1.0)).xyz;
        }
        #if defined(dClipVariant_pixel) && defined(dClipObjects)
            else if (objectClipped || frontDepth >= 1.0) {
                modelPosition = mix(frontModelPosition, modelPosition, sCap);
                viewPosition = (uView * vec4(modelPosition, 1.0)).xyz;
                fragmentDepth = calcDepth(viewPosition) - (0.0000002 / vCylinderStart.w);
                cameraNormal = -clipNormal(modelPosition / uModelScale);
                isCap = true;
            }
        #endif
        return true;
    }

    // back-depth pass: move the exit point towards the entry until it is not clipped
    bool solidInteriorBackCap(in vec3 entryPosition, inout vec3 cameraNormal, inout vec3 modelPosition, inout vec3 viewPosition, inout float fragmentDepth) {
        #if defined(dClipVariant_pixel) && defined(dClipObjects)
            float s = vClipSome > 0.5 ? clipExit(modelPosition / uModelScale, entryPosition / uModelScale, 0.0) : 0.0;
            if (s < 0.0) return false;
            if (s > 0.0) {
                modelPosition = mix(modelPosition, entryPosition, s);
                viewPosition = (uView * vec4(modelPosition, 1.0)).xyz;
                fragmentDepth = calcDepth(viewPosition);
                cameraNormal = -clipNormal(modelPosition / uModelScale);
                isCap = true;
            }
        #endif
        return fragmentDepth < 1.0;
    }
#endif

// adapted from https://www.shadertoy.com/view/4lcSRn
// The MIT License, Copyright 2016 Inigo Quilez
bool CylinderImpostor(
    in vec3 rayOrigin, in vec3 rayDir,
    in vec3 start, in vec3 end, in float radius,
    out vec3 cameraNormal, out bool interior,
    out vec3 modelPosition, out vec3 viewPosition, out float fragmentDepth
){
    vec3 ba = end - start;
    vec3 oc = rayOrigin - start;

    float baba = dot(ba, ba);
    float bard = dot(ba, rayDir);
    float baoc = dot(ba, oc);

    // baba - bard * bard by the cross product, which a float has digits of near the axis; not 0 for a ray along it (seen
    // end on): its hits of the body far away, so it is the caps' within the radius
    vec3 sideways = cross(ba, rayDir);
    float k2 = max(dot(sideways, sideways), 0.000000001 * baba);
    float k1 = baba * dot(oc, rayDir) - baoc * bard;
    float k0 = baba * dot(oc, oc) - baoc * baoc - radius * radius * baba;

    float h = k1 * k1 - k2 * k0;
    if (h < 0.0) return false;

    bool topCap = (vCylinderEnd.w > 0.9 && vCylinderEnd.w < 1.1) || vCylinderEnd.w >= 2.9;
    bool bottomCap = (vCylinderEnd.w > 1.9 && vCylinderEnd.w < 2.1) || vCylinderEnd.w >= 2.9;

    #ifdef dSolidInterior
        bool topInterior = !topCap;
        bool bottomInterior = !bottomCap;
        topCap = true;
        bottomCap = true;
    #else
        bool topInterior = false;
        bool bottomInterior = false;
    #endif

    bool clipped = false;
    bool objectClipped = false;
    float frontT = 0.0;
    // no front yet: at the far plane (depth is reversed)
    float frontDepth = 0.0;
    vec3 frontModelPosition = rayOrigin;

    #if defined(dRenderVariant_depth)
        // back-depth pass wants the farthest intersection
        bool depthBack = uDepthBack;
    #else
        bool depthBack = false;
    #endif

    // body outside
    h = sqrt(h);
    float t = (-k1 - h) / k2;
    float y = baoc + t * bard;
    #ifdef dSolidInterior
        // entry into the closed cylinder: body entry clamped to the end-cap slab
        vec3 entryPosition = rayOrigin + (abs(bard) > 0.0 ? max(t, min(-baoc / bard, (baba - baoc) / bard)) : t) * rayDir;
    #endif
    if (!depthBack && y > 0.0 && y < baba) {
        interior = false;
        cameraNormal = (oc + t * rayDir - ba * y / baba) / radius;
        modelPosition = rayOrigin + t * rayDir;
        viewPosition = (uView * vec4(modelPosition, 1.0)).xyz;
        fragmentDepth = calcDepth(viewPosition);
        frontT = t;
        frontDepth = fragmentDepth;
        frontModelPosition = modelPosition;
        #if defined(dClipVariant_pixel) && defined(dClipObjects)
            if (vClipSome > 0.5 && clipTest(modelPosition / uModelScale)) {
                objectClipped = true;
                fragmentDepth = 2.0;
            }
        #endif
        if (fragmentDepth < 1.0) return true;
        clipped = true;
    }

    if (!clipped && !depthBack) {
        if (topCap && y < 0.0) {
            // top cap
            t = -baoc / bard;
            if (abs(k1 + k2 * t) < h) {
                interior = topInterior;
                cameraNormal = -ba / baba;
                modelPosition = rayOrigin + t * rayDir;
                viewPosition = (uView * vec4(modelPosition, 1.0)).xyz;
                fragmentDepth = calcDepth(viewPosition);
                frontT = t;
                frontDepth = fragmentDepth;
                frontModelPosition = modelPosition;
                #if defined(dClipVariant_pixel) && defined(dClipObjects)
                    if (vClipSome > 0.5 && clipTest(modelPosition / uModelScale)) {
                        objectClipped = true;
                        fragmentDepth = 2.0;
                    }
                #endif
                if (fragmentDepth < 1.0) {
                    #ifdef dSolidInterior
                        if (interior) cameraNormal = -rayDir;
                    #endif
                    #if defined(dClipVariant_pixel) && defined(dClipObjects)
                        return true;
                    #else
                        return !interior;
                    #endif
                }
            }
        } else if (bottomCap && y >= 0.0) {
            // bottom cap
            t = (baba - baoc) / bard;
            if (abs(k1 + k2 * t) < h) {
                interior = bottomInterior;
                cameraNormal = ba / baba;
                modelPosition = rayOrigin + t * rayDir;
                viewPosition = (uView * vec4(modelPosition, 1.0)).xyz;
                fragmentDepth = calcDepth(viewPosition);
                frontT = t;
                frontDepth = fragmentDepth;
                frontModelPosition = modelPosition;
                #if defined(dClipVariant_pixel) && defined(dClipObjects)
                    if (vClipSome > 0.5 && clipTest(modelPosition / uModelScale)) {
                        objectClipped = true;
                        fragmentDepth = 2.0;
                    }
                #endif
                if (fragmentDepth < 1.0) {
                    #ifdef dSolidInterior
                        if (interior) cameraNormal = -rayDir;
                    #endif
                    #if defined(dClipVariant_pixel) && defined(dClipObjects)
                        return true;
                    #else
                        return !interior;
                    #endif
                }
            }
        }
    }

    if (uDoubleSided || solidInterior || depthBack) {
        // body inside
        h = -h;
        t = (-k1 - h) / k2;
        y = baoc + t * bard;
        bool inside = false;
        if (y > 0.0 && y < baba) {
            interior = true;
            cameraNormal = -(oc + t * rayDir - ba * y / baba) / radius;
            modelPosition = rayOrigin + t * rayDir;
            viewPosition = (uView * vec4(modelPosition, 1.0)).xyz;
            fragmentDepth = calcDepth(viewPosition);
            inside = fragmentDepth < 1.0;
        }

        if (!inside) {
            if (topCap && y < 0.0) {
                // top cap
                t = -baoc / bard;
                if (abs(k1 + k2 * t) < -h) {
                    interior = true;
                    cameraNormal = ba / baba;
                    modelPosition = rayOrigin + t * rayDir;
                    viewPosition = (uView * vec4(modelPosition, 1.0)).xyz;
                    fragmentDepth = calcDepth(viewPosition);
                    inside = fragmentDepth < 1.0;
                }
            } else if (bottomCap && y >= 0.0) {
                // bottom cap
                t = (baba - baoc) / bard;
                if (abs(k1 + k2 * t) < -h) {
                    interior = true;
                    cameraNormal = -ba / baba;
                    modelPosition = rayOrigin + t * rayDir;
                    viewPosition = (uView * vec4(modelPosition, 1.0)).xyz;
                    fragmentDepth = calcDepth(viewPosition);
                    inside = fragmentDepth < 1.0;
                }
            }
        }

        // one call site of each: the compilers inline them with their clip loops, per site
        if (inside) {
            #ifdef dSolidInterior
                if (depthBack) {
                    if (!solidInteriorBackCap(entryPosition, cameraNormal, modelPosition, viewPosition, fragmentDepth)) return false;
                } else if (!solidInteriorCap(rayOrigin, rayDir, frontT, t, frontDepth, objectClipped, frontModelPosition, cameraNormal, modelPosition, viewPosition, fragmentDepth)) return false;
            #endif
            return true;
        }
    }

    return false;
}

void main() {
    vec3 rayDir = mix(normalize(vModelPosition - uCameraPosition), uCameraDir, uIsOrtho);
    // by the start, for the precision of a long cylinder seen nearly end on: the quad is before all of it
    vec3 rayOrigin = vModelPosition + dot(vCylinderStart.xyz - vModelPosition, rayDir) * rayDir;

    vec3 cameraNormal;
    vec3 modelPosition;
    vec3 viewPosition;
    float fragmentDepth;
    bool hit = CylinderImpostor(rayOrigin, rayDir, vCylinderStart.xyz, vCylinderEnd.xyz, vCylinderStart.w, cameraNormal, interior, modelPosition, viewPosition, fragmentDepth);
    if (!hit) discard;

    if (fragmentDepth < 0.0) discard;
    if (fragmentDepth > 1.0) discard;

    #if defined(dRenderVariant_emissive)
        gl_FragDepthEXT = emissiveDepth(fragmentDepth, interior);
    #else
        gl_FragDepthEXT = fragmentDepth;
    #endif

    vec3 vViewPosition = viewPosition;
    vec3 vModelPosition = modelPosition;

    ${fade_lod_instance}
    #if defined(dClipVariant_pixel) && defined(dClipObjects)
        if (!isCap && vClipSome > 0.5) {
            ${clip_pixel}
        }
    #endif

    #ifdef dNeedsNormal
        mat3 normalMatrix = adjoint(uView);
        vec3 normal = normalize(normalMatrix * -normalize(cameraNormal));
        ${round_normal_change('vCylinderStart.w')}
    #endif

    #if defined(dEndColor)
        vec4 stickColor = vColor;
        vec3 axis = vCylinderEnd.xyz - vCylinderStart.xyz;
        if (dot(vModelPosition - vCylinderStart.xyz, axis) > 0.5 * dot(axis, axis)) stickColor.rgb = vEndColor;
        #define vColor stickColor
    #elif defined(dAxisColor)
        vec4 stickColor = vColor;
        vec3 axis = vCylinderEnd.xyz - vCylinderStart.xyz;
        stickColor.rgb = mix(vColor.rgb, vEndColor, clamp(dot(vModelPosition - vCylinderStart.xyz, axis) / dot(axis, axis), 0.0, 1.0));
        #define vColor stickColor
    #endif
    ${assign_material_color}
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
