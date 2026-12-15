/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */
import { common } from './chunks/common.glsl.js';
import { read_from_texture } from './chunks/read-from-texture.glsl.js';
import { common_frag_params } from './chunks/common-frag-params.glsl.js';
import { common_clip } from './chunks/common-clip.glsl.js';
import { fade_lod } from './chunks/fade-lod.glsl.js';
import { clip_pixel } from './chunks/clip-pixel.glsl.js';
import { check_picking_alpha } from './chunks/check-picking-alpha.glsl.js';
import { apply_marking } from './chunks/apply-marking.glsl.js';
import { apply_marker_color } from './chunks/apply-marker-color.glsl.js';
import { apply_fog } from './chunks/apply-fog.glsl.js';
import { wboit_write } from './chunks/wboit-write.glsl.js';
import { dpoit_write } from './chunks/dpoit-write.glsl.js';

export const image_frag = `
precision highp float;
precision highp int;

${common}
${read_from_texture}
${common_frag_params}
${common_clip}

#if defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
    #ifdef dOverpaint
        #if defined(dOverpaintType_texture)
            varying vec4 vOverpaint;
        #endif
    #endif
#endif

#if defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)
    #ifdef dEmissive
        #if defined(dEmissiveType_texture)
            varying float vEmissive;
        #endif
    #endif
#endif

#ifdef dTransparency
    #if defined(dTransparencyType_texture)
        varying float vTransparency;
    #endif
#endif

varying vec2 vUv;
varying float vInstance;
varying vec3 vPosition;

#if defined(dImageSource_volume)
    varying vec3 vGridPosition;

    // the value at a place in the grid, a grid point at a texel's centre
    // a grid point's own texel read exactly (a filter's weights carry a few bits only: a read a hair off the centre
    // takes some of the neighbour's value where the device does not snap), a place between grid points filtered
    float gridValue(vec3 p) {
        vec3 node = floor(p + 0.5);
        if (all(lessThan(abs(p - node), vec3(1e-3)))) {
            ivec3 size = textureSize(tGridTex, 0);
            return texelFetch(tGridTex, clamp(ivec3(node), ivec3(0), size - 1), 0).r;
        }
        return textureLod(tGridTex, (p + 0.5) / uGridDim, 0.0).r;
    }
#endif

#if defined(dInterpolation_catmulrom) || defined(dInterpolation_mitchell) || defined(dInterpolation_bspline)
    #define dInterpolation_cubic
#endif

#if defined(dInterpolation_cubic)
    #if defined(dInterpolation_catmulrom) || defined(dInterpolation_mitchell)
        #if defined(dInterpolation_catmulrom)
            const float B = 0.0;
            const float C = 0.5;
        #elif defined(dInterpolation_mitchell)
            const float B = 0.333;
            const float C = 0.333;
        #endif

        float cubicFilter(float x){
            float f = x;
            if (f < 0.0) {
                f = -f;
            }
            if (f < 1.0) {
                return ((12.0 - 9.0 * B - 6.0 * C) * (f * f * f) +
                    (-18.0 + 12.0 * B + 6.0 * C) * (f * f) +
                    (6.0 - 2.0 * B)) / 6.0;
            }else if (f >= 1.0 && f < 2.0){
                return ((-B - 6.0 * C) * ( f * f * f)
                    + (6.0 * B + 30.0 * C) * (f * f) +
                    (-(12.0 * B) - 48.0 * C) * f +
                    8.0 * B + 24.0 * C) / 6.0;
            }else{
                return 0.0;
            }
        }
    #elif defined(dInterpolation_bspline)
        float cubicFilter(float x) {
            float f = x;
            if (f < 0.0) {
                f = -f;
            }
            if (f >= 0.0 && f <= 1.0){
                return (2.0 / 3.0) + (0.5) * (f * f * f) - (f * f);
            } else if (f > 1.0 && f <= 2.0) {
                return 1.0 / 6.0 * pow((2.0 - f), 3.0);
            }
            return 1.0;
        }
    #endif

    #if defined(dImageSource_volume)
        // 4 × 4 reads around the fragment along the lattice's steps, weighted as the texels' (\`biCubic\`)
        float gridCubic(vec3 p, vec2 uv) {
            vec2 f = fract(uv);
            float nSum = 0.0;
            float nDenom = 0.0;
            for (float m = -1.0; m <= 2.0; ++m) {
                for (float n = -1.0; n <= 2.0; ++n) {
                    float c = abs(cubicFilter(m - f.x) * cubicFilter(n - f.y));
                    nSum += gridValue(p + (m - f.x) * uGridStepU + (n - f.y) * uGridStepV) * c;
                    nDenom += c;
                }
            }
            return nSum / nDenom;
        }
    #endif

    vec4 biCubic(sampler2D tex, vec2 texCoord) {
        vec2 texelSize = 1.0 / uImageTexDim;
        texCoord -= texelSize / 2.0;
        vec4 nSum = vec4(0.0);
        float nDenom = 0.0;
        vec2 cell = fract(texCoord * uImageTexDim);
        for (float m = -1.0; m <= 2.0; ++m) {
            for (float n = -1.0; n <= 2.0; ++n) {
                vec4 vecData = texture2D(tex, texCoord + texelSize * vec2(m, n));
                float c = abs(cubicFilter(m - cell.x) * cubicFilter(-n + cell.y));
                nSum += vecData * c;
                nDenom += c;
            }
        }
        return nSum / nDenom;
    }
#endif

#if defined(dImageSource_volume)
    // the slab's samples along the normal taken together (in the grid, the middle one always), its reads linear or the
    // nearest cell's; else the cell's value, or the cubic interpolation's
    float sliceValue(vec3 cell) {
        if (uSlabCount > 0) {
            // the cell's grid point, or the lattice point nearest (a texel's centre), within the grid: drawn whole
            vec3 p = uSlabAtCell
                ? cell
                : clamp(vGridPosition + (floor(vUv.x + 0.5) - vUv.x) * uGridStepU + (floor(vUv.y + 0.5) - vUv.y) * uGridStepV, vec3(0.0), uGridDim - 1.0);
            float c = float(uSlabCount - 1) * 0.5;
            float sum = 0.0;
            float n = 0.0;
            float hi = 0.0;
            float lo = 1.0;
            for (int i = 0; i < 63; ++i) {
                if (i >= uSlabCount) break;
                float o = float(i) - c;
                vec3 q = p + o * uSlabStep;
                vec3 qc = floor(q + 0.5 - 1e-3);
                if (o != 0.0 && (any(lessThan(qc, vec3(0.0))) || any(greaterThan(qc, uGridDim - 1.0)))) continue;
                #if defined(dInterpolation_nearest)
                    float v = gridValue(uSlabAtCell ? q : qc);
                #else
                    float v = gridValue(q);
                #endif
                sum += v;
                n += 1.0;
                hi = max(hi, v);
                lo = min(lo, v);
            }
            return uSlabAggregation == 1 ? hi : uSlabAggregation == 2 ? lo : sum / n;
        }
        #if defined(dInterpolation_cubic)
            return gridCubic(vGridPosition, vUv);
        #else
            return gridValue(cell);
        #endif
    }
#endif

void main() {
    if (uTrimType != 0 && getSignedDistance(vPosition, uTrimType, uTrimCenter, uTrimRotation, uTrimScale, uTrimTransform) > 0.0) discard;

    ${fade_lod}
    ${clip_pixel}

    #if defined(dImageSource_volume)
        // the cell of the nearest grid point, the lower halfway between two (a plane through the middle of an even
        // grid); none outside the box of the cells
        vec3 cell = floor(vGridPosition + 0.5 - 1e-3);
        if (any(lessThan(cell, vec3(0.0))) || any(greaterThan(cell, uGridDim - 1.0))) discard;
        #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
            float value = sliceValue(cell);
        #else
            // no colour: where the level cuts nothing, nothing read
            float value = uIsoLevel > 0.0 ? sliceValue(cell) : 1.0;
        #endif
        if (value < uIsoLevel) discard;

        #if defined(dColorType_direct) && defined(dUsePalette)
            float paletteValue = (value - uPaletteDomain[0]) / (uPaletteDomain[1] - uPaletteDomain[0]);
            vec4 material = vec4(texture2D(tPalette, vec2(clamp(paletteValue, 0.0, 1.0), 0.0)).rgb, uAlpha);
        #else
            vec4 material = vec4(uColor * clamp(value, 0.0, 1.0), uAlpha);
        #endif

        float fragmentDepth = gl_FragCoord.z;

        ivec3 gridPoint = ivec3(cell) * uGridStrides;
        GroupId group = gridPoint.x + gridPoint.y + gridPoint.z;
    #else
        #if defined(dInterpolation_cubic)
            #ifdef dUsePalette
                vec4 material = texture2D(tImageTex, vUv);
                if (material.rgb != vec3(1.0)) {
                    material = biCubic(tImageTex, vUv);
                }
            #else
                vec4 material = biCubic(tImageTex, vUv);
            #endif
        #else
            vec4 material = texture2D(tImageTex, vUv);
        #endif

        if (uIsoLevel >= 0.0) {
            #if defined(dInterpolation_nearest)
                // the texel's own value, as its colour: a texel cut whole, as the volume's source cuts a cell
                vec2 valueUv = (floor(vUv * uImageTexDim) + 0.5) / uImageTexDim;
            #else
                vec2 valueUv = vUv;
            #endif
            if (texture2D(tValueTex, valueUv).r < uIsoLevel) discard;

            material.a = uAlpha;
        } else {
            if (material.a == 0.0) discard;
            // an alpha of 1 interpolated may round below it (texels are in steps of 1/255)
            if (material.a > 0.998) material.a = 1.0;

            material.a *= uAlpha;
        }

        float fragmentDepth = gl_FragCoord.z;

        // the group in four bytes (id + 1, the top byte in alpha), -1 where none; the data index an integer (WebGL2)
        GroupId group = unpackGroupId(texture2D(tGroupTex, vUv));
    #endif
    #if __VERSION__ == 100
        float dataIndex = uInstanceGranularity ? vInstance : vInstance * float(uGroupCount) + group;
    #else
        int dataIndex = uInstanceGranularity ? int(vInstance) : int(vInstance) * uGroupCount + group;
    #endif
    // the layers' (overpaint and its kin): by instance past a bound of their own (\`MaxLayerEntries\`)
    #if __VERSION__ == 100
        float layerIndex = uLayerInstanceGranularity ? vInstance : vInstance * float(uGroupCount) + group;
    #else
        int layerIndex = uLayerInstanceGranularity ? int(vInstance) : int(vInstance) * uGroupCount + group;
    #endif

    // apply per-group transparency
    #if defined(dTransparency) && (defined(dRenderVariant_pick) || defined(dRenderVariant_color) || defined(dRenderVariant_emissive) || defined(dRenderVariant_tracing) || defined(dRenderVariant_marking))
        float transparency = 0.0;
        #if defined(dTransparencyType_texture)
            // an empty pixel (no group) has no data
            if (group != GroupId(-1)) transparency = read_tTransparency(layerIndex).r;
        #endif
        transparency *= uTransparencyStrength;

        float ta = 1.0 - transparency;
        if (transparency < 0.09) ta = 1.0; // hard cutoff looks better

        #if defined(dRenderVariant_pick)
            if (ta * uAlpha < uPickingAlphaThreshold)
                discard; // ignore so the element below can be picked
        #elif defined(dRenderVariant_emissive)
            if (ta < 1.0)
                discard; // emissive not supported with transparency
        #elif defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_marking)
            material.a *= ta;
        #endif
    #endif

    if ((uRenderMask == MaskOpaque && material.a < 1.0) ||
        (uRenderMask == MaskTransparent && material.a == 1.0)
    ) {
        discard;
    }

    #if defined(dNeedsMarker)
        float marker = uMarker;
        if (group == GroupId(-1)) {
            marker = 0.0;
        } else if (uMarker == -1.0) {
            marker = read_tMarker(dataIndex).r;
            marker = floor(marker * 255.0 + 0.5); // rounding required to work on some cards on win
        }
    #endif

    #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)
        float emissive = uEmissive;
        if (group == GroupId(-1)) {
            emissive = 0.0;
        } else {
            #ifdef dEmissive
                #if defined(dEmissiveType_texture)
                    emissive += read_tEmissive(layerIndex).r * uEmissiveStrength;
                #endif
            #endif
        }
    #endif

    #if defined(dRenderVariant_pick)
        if (group == GroupId(-1)) discard;

        ${check_picking_alpha}
        #ifdef requiredDrawBuffers
            gl_FragColor = packPickId(uObjectId);
            gl_FragData[1] = packPickId(vInstance);
            gl_FragData[2] = packPickId(group);
            gl_FragData[3] = packDepthToRGBA(fragmentDepth);
        #else
            if (uPickType == 1) {
                gl_FragColor = packPickId(uObjectId);
            } else if (uPickType == 2) {
                gl_FragColor = packPickId(vInstance);
            } else {
                gl_FragColor = packPickId(group);
            }
        #endif
    #elif defined(dRenderVariant_depth)
        if (uRenderMask == MaskOpaque) {
            gl_FragColor = packDepthToRGBA(fragmentDepth);
        } else if (uRenderMask == MaskTransparent) {
            gl_FragColor = packDepthWithAlphaToRGBA(fragmentDepth, material.a);
        }
    #elif defined(dRenderVariant_marking)
        ${apply_marking}
        gl_FragColor = material;
    #elif defined(dRenderVariant_emissive)
        gl_FragColor = vec4(emissive);
    #elif defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
        #if defined(dUsePalette) && !defined(dImageSource_volume)
            if (material.rgb == vec3(1.0)) {
                material.rgb = uPaletteDefault;
            } else {
                float v = ((material.r * 256.0 * 256.0 * 255.0 + material.g * 256.0 * 255.0 + material.b * 255.0) - 1.0) / PALETTE_SCALE;
                material.rgb = texture2D(tPalette, vec2(v, 0.0)).rgb;
            }
        #endif

        // mix material with overpaint
        #if defined(dOverpaint)
            vec4 overpaint = vec4(0.0);
            if (group != GroupId(-1)) {
                #if defined(dOverpaintType_texture)
                    overpaint = read_tOverpaint(layerIndex);
                #endif
                overpaint *= uOverpaintStrength;
            }
            material.rgb = mix(material.rgb, overpaint.rgb, overpaint.a);
        #endif

        // the colour in linear light (dLinearColor): the image's or its palette's
        #ifdef dLinearColor
            material.rgb = sRGBToLinear(material).rgb;
        #endif

        gl_FragColor = material;
        ${apply_marker_color}

        #if defined(dRenderVariant_color)
            ${apply_fog}
            ${wboit_write}
            ${dpoit_write}
        #elif defined(dRenderVariant_tracing)
            // the lit colour at most 1, as an 8-bit input stores it (the emission is the normal's alpha)
            gl_FragColor = clamp(gl_FragColor, 0.0, 1.0);
            gl_FragData[1] = packNormalToRGBA(normalize(vViewPosition), emissive);
            gl_FragData[2] = vec4(material.rgb, uDensity);
        #endif
    #endif
}
`;
