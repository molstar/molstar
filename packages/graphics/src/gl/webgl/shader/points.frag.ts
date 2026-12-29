/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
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
import { apply_occlusion } from './chunks/apply-occlusion.glsl.js';

export const points_frag = `
precision highp float;
precision highp int;

${common}
${common_frag_params}
${color_frag_params}
${common_clip}

/** position of the fragment within the point quad, from (0, 0) to (1, 1) */
varying vec2 vPointCoord;

const vec2 center = vec2(0.5);
const float radius = 0.5;

void main(){
    ${fade_lod}
    // pixel clipping in the vertex stage: the point's fragments are all at its center

    float fragmentDepth = gl_FragCoord.z;
    ${assign_material_color}

    #if defined(dPointStyle_circle)
        float dist = distance(vPointCoord, center);
        if (dist > radius) discard;
    #elif defined(dPointStyle_ring)
        // a ring: the circle less an inner one, its width a fraction of the radius
        float dist = distance(vPointCoord, center);
        if (dist > radius || dist < radius * (1.0 - uPointRingWidth)) discard;
    #elif defined(dPointStyle_fuzzy)
        float dist = distance(vPointCoord, center);
        float fuzzyAlpha = 1.0 - smoothstep(0.0, radius, dist);
        if (fuzzyAlpha < 0.0001) discard;
    #endif

    #if defined(dPointStyle_fuzzy) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_marking))
        material.a *= fuzzyAlpha;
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
