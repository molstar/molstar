/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { clip_functions_wgsl, clip_pixel_wgsl } from './chunks/clip.wgsl.js';
import { common_wgsl } from './chunks/common.wgsl.js';
import { apply_fog_wgsl, apply_marker_wgsl, material_functions_wgsl } from './chunks/material.wgsl.js';
import {
  dpoit_output_wgsl,
  fragment_output_wgsl,
  marking_output_wgsl,
  tracing_output_wgsl,
  wboit_output_wgsl,
} from './chunks/output.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { texture_sample_wgsl } from './chunks/quad.wgsl.js';
import { read_from_texture_wgsl } from './chunks/read-from-texture.wgsl.js';

/**
 * Images: a textured quad per instance with colors (\`tImageTex\`), groups (\`tGroupTex\`) and values (\`tValueTex\`,
 * for iso-level cut-offs) per texel, optionally cubic interpolation, trimmed by a shape; or (\`dImageSource_volume\`)
 * a plane through a volume's grid texture (\`tGridTex\`), a cell drawn per grid point, its value read where it is drawn
 */
export const image_wgsl = /* wgsl */ `
${common_wgsl}
${read_from_texture_wgsl}
${material_functions_wgsl}
${clip_functions_wgsl}
${packing_wgsl}
#if defined(dImageSource_volume)
    // the value at a place in the grid, a grid point at a texel's centre: a grid point's own texel read exactly (a
    // filter's weights carry a few bits only, so a read a hair off the centre takes some of the neighbour's value on a
    // device that does not snap: software rasterizers), a place between grid points filtered
    fn gridValue(p: vec3<f32>) -> f32 {
        let node = round(p);
        if (all(abs(p - node) < vec3<f32>(1e-3))) {
            let size = vec3<i32>(textureDimensions(tGridTex));
            return textureLoad(tGridTex, clamp(vec3<i32>(node), vec3<i32>(0), size - 1), 0).r;
        }
        return textureSampleLevel(tGridTex, sLinear, (p + 0.5) / uObject.uGridDim, 0.0).r;
    }
#else
    ${texture_sample_wgsl('tImageTex')}
    ${texture_sample_wgsl('tGroupTex')}
    ${texture_sample_wgsl('tValueTex')}
#endif

const PaletteScale = 16777214.0; // (1 << 24) - 2

struct VertexOutput {
    @builtin(position) position: vec4<f32>,
    @location(0) vModelPosition: vec3<f32>,
    @location(1) vViewPosition: vec3<f32>,
    @location(2) vUv: vec2<f32>,
    @location(3) @interpolate(flat) vInstance: f32,
    @location(4) vPosition: vec3<f32>,
    @location(5) vGridPosition: vec3<f32>,
};

${fragment_output_wgsl()}

@vertex
fn vertexMain(in: VertexInput) -> VertexOutput {
    var out: VertexOutput;
    let transform = affineTransform(in.aTransform0, in.aTransform1, in.aTransform2);
    // the transient transform of an object shown moved (\`uObjectTransform\`) after the instance's
    // the position transformed, not the matrices multiplied first
    let world = uObject.uObjectTransform * (transform * vec4<f32>(in.aPosition, 1.0));
    out.vModelPosition = (uGlobal.uModel * world).xyz;
    let mvPosition = uGlobal.uModelView * world;
    out.vViewPosition = mvPosition.xyz;
    out.position = uGlobal.uProjection * mvPosition;
    out.vUv = in.aUv;
    out.vInstance = f32(in.aInstance);
    out.vPosition = in.aPosition;
    #if defined(dImageSource_volume)
        out.vGridPosition = in.aGridPosition;
    #else
        out.vGridPosition = vec3<f32>(0.0);
    #endif
    return out;
}

#if defined(dInterpolation_catmulrom) || defined(dInterpolation_mitchell) || defined(dInterpolation_bspline)
    #define dInterpolation_cubic
#endif

#if defined(dInterpolation_cubic)
    #if defined(dInterpolation_catmulrom) || defined(dInterpolation_mitchell)
        #if defined(dInterpolation_catmulrom)
            const B = 0.0;
            const C = 0.5;
        #else
            const B = 0.333;
            const C = 0.333;
        #endif

        fn cubicFilter(x: f32) -> f32 {
            let f = abs(x);
            if (f < 1.0) {
                return ((12.0 - 9.0 * B - 6.0 * C) * (f * f * f) + (-18.0 + 12.0 * B + 6.0 * C) * (f * f) + (6.0 - 2.0 * B)) / 6.0;
            } else if (f >= 1.0 && f < 2.0) {
                return ((-B - 6.0 * C) * (f * f * f) + (6.0 * B + 30.0 * C) * (f * f) + (-(12.0 * B) - 48.0 * C) * f + 8.0 * B + 24.0 * C) / 6.0;
            }
            return 0.0;
        }
    #else
        fn cubicFilter(x: f32) -> f32 {
            let f = abs(x);
            if (f >= 0.0 && f <= 1.0) {
                return (2.0 / 3.0) + 0.5 * (f * f * f) - (f * f);
            } else if (f > 1.0 && f <= 2.0) {
                return 1.0 / 6.0 * pow(2.0 - f, 3.0);
            }
            return 1.0;
        }
    #endif

    #if defined(dImageSource_volume)
    // 4 × 4 reads around the fragment along the lattice's steps, weighted as the texels' (\`biCubic\`)
    fn gridCubic(p: vec3<f32>, uv: vec2<f32>) -> f32 {
        let f = fract(uv);
        var nSum = 0.0;
        var nDenom = 0.0;
        for (var m = -1.0; m <= 2.0; m += 1.0) {
            for (var n = -1.0; n <= 2.0; n += 1.0) {
                let c = abs(cubicFilter(m - f.x) * cubicFilter(n - f.y));
                nSum += gridValue(p + (m - f.x) * uObject.uGridStepU + (n - f.y) * uObject.uGridStepV) * c;
                nDenom += c;
            }
        }
        return nSum / nDenom;
    }
    #else
    fn biCubic(texCoordIn: vec2<f32>) -> vec4<f32> {
        let texDim = uObject.uImageTexDim;
        let texelSize = 1.0 / texDim;
        let texCoord = texCoordIn - texelSize / 2.0;
        var nSum = vec4<f32>(0.0);
        var nDenom = 0.0;
        let cell = fract(texCoord * texDim);
        for (var m = -1.0; m <= 2.0; m += 1.0) {
            for (var n = -1.0; n <= 2.0; n += 1.0) {
                let vecData = sample_tImageTex(texCoord + texelSize * vec2<f32>(m, n));
                let c = abs(cubicFilter(m - cell.x) * cubicFilter(-n + cell.y));
                nSum += vecData * c;
                nDenom += c;
            }
        }
        return nSum / nDenom;
    }
    #endif
#endif

#if defined(dImageSource_volume)
    // the slab's samples along the normal taken together (in the grid, the middle one always), its reads linear or the
    // nearest cell's; else the cell's value, or the cubic interpolation's
    fn sliceValue(cell: vec3<f32>, gridPosition: vec3<f32>, uv: vec2<f32>) -> f32 {
        let count = uObject.uSlabCount;
        if (count > 0) {
            // the cell's grid point, or the lattice point nearest (a texel's centre), within the grid: drawn whole
            let node = floor(uv + 0.5) - uv;
            let lattice = clamp(gridPosition + node.x * uObject.uGridStepU + node.y * uObject.uGridStepV, vec3<f32>(0.0), uObject.uGridDim - 1.0);
            let p = select(lattice, cell, uObject.uSlabAtCell != 0u);
            let c = f32(count - 1) * 0.5;
            var sum = 0.0;
            var n = 0.0;
            var hi = 0.0;
            var lo = 1.0;
            for (var i = 0; i < 63; i++) {
                if (i >= count) {
                    break;
                }
                let o = f32(i) - c;
                let q = p + o * uObject.uSlabStep;
                let qc = floor(q + 0.5 - 1e-3);
                if (o != 0.0 && (any(qc < vec3<f32>(0.0)) || any(qc > uObject.uGridDim - 1.0))) {
                    continue;
                }
                #if defined(dInterpolation_nearest)
                    let v = gridValue(select(qc, q, uObject.uSlabAtCell != 0u));
                #else
                    let v = gridValue(q);
                #endif
                sum += v;
                n += 1.0;
                hi = max(hi, v);
                lo = min(lo, v);
            }
            let aggregation = uObject.uSlabAggregation;
            return select(select(sum / n, lo, aggregation == 2), hi, aggregation == 1);
        }
        #if defined(dInterpolation_cubic)
            return gridCubic(gridPosition, uv);
        #else
            return gridValue(cell);
        #endif
    }
#endif

@fragment
fn fragmentMain(in: VertexOutput) -> FragmentOutput {
    var out: FragmentOutput;
    // images have no per-group clipping flags
    let clipFlag = 0;

    let trimType = uObject.uTrimType;
    if (trimType != 0 && getShapeSignedDistance(in.vPosition, trimType, uObject.uTrimCenter, uObject.uTrimRotation, uObject.uTrimScale, uObject.uTrimTransform) > 0.0) {
        discard;
    }

    if (fadeLod(in.position, in.vModelPosition)) {
        discard;
    }
    ${clip_pixel_wgsl('in.vModelPosition')}

    let uv = in.vUv;
    let alpha = uMaterial.uAlpha;
    #if defined(dImageSource_volume)
        // the cell of the nearest grid point, the lower halfway between two (a plane through the middle of an even
        // grid); none outside the box of the cells
        let cell = floor(in.vGridPosition + 0.5 - 1e-3);
        if (any(cell < vec3<f32>(0.0)) || any(cell > uObject.uGridDim - 1.0)) {
            discard;
        }
        #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
            let value = sliceValue(cell, in.vGridPosition, uv);
        #else
            // no colour: where the level cuts nothing, nothing read
            var value = 1.0;
            if (uObject.uIsoLevel > 0.0) {
                value = sliceValue(cell, in.vGridPosition, uv);
            }
        #endif
        if (value < uObject.uIsoLevel) {
            discard;
        }
        #if defined(dColorType_direct) && defined(dUsePalette)
            let domain = uObject.uPaletteDomain;
            let paletteValue = clamp((value - domain.x) / (domain.y - domain.x), 0.0, 1.0);
            var material = vec4<f32>(sample_tPalette(vec2<f32>(paletteValue, 0.0)).rgb, alpha);
        #else
            var material = vec4<f32>(uMaterial.uColor * clamp(value, 0.0, 1.0), alpha);
        #endif

        let gridPoint = vec3<i32>(cell) * uObject.uGridStrides;
        let group = gridPoint.x + gridPoint.y + gridPoint.z;
    #else
        #if defined(dInterpolation_cubic)
            #if defined(dUsePalette)
                var material = sample_tImageTex(uv);
                if (any(material.rgb != vec3<f32>(1.0))) {
                    material = biCubic(uv);
                }
            #else
                var material = biCubic(uv);
            #endif
        #else
            var material = sample_tImageTex(uv);
        #endif

        if (uObject.uIsoLevel >= 0.0) {
            #if defined(dInterpolation_nearest)
                // the texel's own value, as its colour: a texel cut whole, as the volume's source cuts a cell
                let valueUv = (floor(uv * uObject.uImageTexDim) + 0.5) / uObject.uImageTexDim;
            #else
                let valueUv = uv;
            #endif
            if (sample_tValueTex(valueUv).r < uObject.uIsoLevel) {
                discard;
            }
            material.a = alpha;
        } else {
            if (material.a == 0.0) {
                discard;
            }
            // an alpha of 1 interpolated may round below it (texels are in steps of 1/255)
            if (material.a > 0.998) {
                material.a = 1.0;
            }
            material.a *= alpha;
        }

        // the group in four bytes (id + 1, the top byte in alpha), -1 where none
        let b = vec4<u32>(sample_tGroupTex(uv) * 255.0 + 0.5);
        let group = i32(((b.a << 24u) | (b.r << 16u) | (b.g << 8u) | b.b) - 1u);
    #endif

    let fragmentDepth = in.position.z;
    let interior = false;
    let instance = i32(in.vInstance);
    // the marker and layer data per instance or group instance, an integer
    let dataIndex = select(instance * i32(uObject.uGroupCount) + group, instance, uObject.uInstanceGranularity != 0u);
    // the layers' (overpaint and its kin): by instance past a bound of their own (\`MaxLayerEntries\`)
    let layerIndex = select(instance * i32(uObject.uGroupCount) + group, instance, uObject.uLayerInstanceGranularity != 0u);

    // per-group transparency
    #if defined(dTransparency) && !defined(dRenderVariant_depth)
        #if defined(dTransparencyType_texture)
            // an empty pixel (no group) has no data
            var transparency = select(read_tTransparency(layerIndex).r, 0.0, group == -1);
        #else
            var transparency = 0.0;
        #endif
        transparency *= uMaterial.uTransparencyStrength;

        var ta = 1.0 - transparency;
        if (transparency < 0.09) {
            ta = 1.0; // hard cutoff looks better
        }

        #if defined(dRenderVariant_pick)
            if (ta * alpha < uGlobal.uPickingAlphaThreshold) {
                discard; // ignore so the element below can be picked
            }
        #elif defined(dRenderVariant_emissive)
            if (ta < 1.0) {
                discard; // emissive not supported with transparency
            }
        #else
            material.a *= ta;
        #endif
    #endif

    let renderMask = uGlobal.uRenderMask;
    if ((renderMask == MaskOpaque && material.a < 1.0) || (renderMask == MaskTransparent && material.a == 1.0)) {
        discard;
    }

    #if defined(dNeedsMarker)
        var marker = uObject.uMarker;
        if (group == -1) {
            marker = 0.0;
        } else if (uObject.uMarker == -1.0) {
            marker = read_tMarker(dataIndex).r;
            marker = floor(marker * 255.0 + 0.5);
        }
    #endif

    #if defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)
        var emissive = uMaterial.uEmissive;
        if (group == -1) {
            emissive = 0.0;
        } else {
            #if defined(dEmissive)
                #if defined(dEmissiveType_texture)
                    emissive += read_tEmissive(layerIndex).r * uMaterial.uEmissiveStrength;
                #endif
            #endif
        }
    #endif

    #if defined(dRenderVariant_pick)
        if (group == -1) {
            discard;
        }
        let pickViewZ = depthToViewZ(uGlobal.uIsOrtho, fragmentDepth, uGlobal.uNear, uGlobal.uFar);
        let pickFogAlpha = (1.0 - smoothstep(uGlobal.uFogNear, uGlobal.uFogFar, abs(pickViewZ))) * alpha;
        // if not opaque enough ignore so the element below can be picked
        // widgets are picked at any opacity (uPickingAlphaMin 1)
        if (max(alpha, uMaterial.uPickingAlphaMin) < uGlobal.uPickingAlphaThreshold || pickFogAlpha < 0.1) {
            discard;
        }
        out.object = packPickId(u32(uObject.uObjectId));
        out.instance = packPickId(u32(instance));
        out.group = packPickId(u32(group));
        out.depth = packDepthToRGBA(fragmentDepth);
    #elif defined(dRenderVariant_depth)
        if (renderMask == MaskTransparent) {
            out.color = packDepthWithAlphaToRGBA(fragmentDepth, material.a);
        } else {
            out.color = packDepthToRGBA(fragmentDepth);
        }
    #elif defined(dRenderVariant_marking)
        ${marking_output_wgsl}
    #elif defined(dRenderVariant_emissive)
        out.color = vec4<f32>(emissive);
    #else
        #if defined(dUsePalette) && !defined(dImageSource_volume)
            if (all(material.rgb == vec3<f32>(1.0))) {
                material = vec4<f32>(uObject.uPaletteDefault, material.a);
            } else {
                let v = ((material.r * 256.0 * 256.0 * 255.0 + material.g * 256.0 * 255.0 + material.b * 255.0) - 1.0) / PaletteScale;
                material = vec4<f32>(sample_tPalette(vec2<f32>(v, 0.0)).rgb, material.a);
            }
        #endif

        // mix material with overpaint
        #if defined(dOverpaint)
            var overpaint = vec4<f32>(0.0);
            if (group != -1) {
                #if defined(dOverpaintType_texture)
                    overpaint = read_tOverpaint(layerIndex);
                #endif
                overpaint *= uMaterial.uOverpaintStrength;
            }
            material = vec4<f32>(mix(material.rgb, overpaint.rgb, overpaint.a), material.a);
        #endif

        // the colour in linear light (dLinearColor): the image's or its palette's
        #if defined(dLinearColor)
            material = vec4<f32>(sRGBToLinear3(material.rgb), material.a);
        #endif

        var color = material;
        ${apply_marker_wgsl}
        #if defined(dRenderVariant_tracing)
            ${tracing_output_wgsl('normalize(in.vViewPosition)')}
        #else
            ${apply_fog_wgsl}
            ${wboit_output_wgsl}
            ${dpoit_output_wgsl}
            out.color = color;
        #endif
    #endif
    return out;
}
`;
