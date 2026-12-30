/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { bounded_uv_glsl } from '../chunks/bounded-uv.glsl.js';
import { common } from '../chunks/common.glsl.js';

// The mark's kind in the mask's blue (0 select, 1/3 secondary, 2/3 primary, 1 highlight) is antialiased, so a texel
// across a highlight|select seam averages the two and reads as a tone: `resolveKind` takes a tone read next to a
// highlight or select texel (`n`, the neighbours' kinds by `kindAt`, -1 where barely covered) as that one, hover > select
// > the tones (the fill's from the texels around it, the edge's from its own samples). No comments in the shader
// strings: they ship in the start.
export const overlay_frag = `
precision highp float;

${common}
${bounded_uv_glsl}

// occlusion at \`coords\`, depth-aware upsampled from a lower SSAO resolution with the scene's opaque depth
float getOcclusion(const in vec2 coords) {
    #ifdef dOcclusionUpsample
        #ifdef dPackedDepth
            float depth = unpackRGBAToDepth(texture2D(tDepth, coords));
        #else
            float depth = texture2D(tDepth, coords).r;
        #endif
        float viewZ = depthToViewZ(uIsOrtho, depth, uNear, uFar);
        return getSsaoUpsampled(tSsaoDepth, uOcclusionGridSize, uOcclusionTexSize, coords + uOcclusionOffset, viewZ, uNear, uFar);
    #else
        return unpackSsao(texture2D(tSsaoDepth, coords + uOcclusionOffset));
    #endif
}

// occlusion of the front transparent layer at \`coords\`, at its \`depth\` (0: none there)
float getOcclusionTransparent(const in vec2 coords, const in float depth) {
    if (!uHasSsaoTransparent || depth == 0.0) return 1.0;
    #ifdef dOcclusionUpsample
        float viewZ = depthToViewZ(uIsOrtho, depth, uNear, uFar);
        return getSsaoUpsampled(tSsaoDepthTransparent, uOcclusionGridSize, uOcclusionTexSize, coords + uOcclusionOffset, viewZ, uNear, uFar);
    #else
        return unpackSsao(texture2D(tSsaoDepthTransparent, coords + uOcclusionOffset));
    #endif
}

// mixes toward the SSAO occlusion color, like the postprocessing pass
vec3 applyOcclusion(const in vec3 color, const in float occlusion, const in float fogAlpha) {
    vec3 occlusionColor = uTransparentBackground ? uOcclusionColor * fogAlpha : mix(uFogColor, uOcclusionColor, fogAlpha);
    return mix(occlusionColor, color, occlusion);
}

// the path traced occlusion and shadows, i.e. the base image relative to the direct shading
float getTracedShading(const in float baseLuminance, const in float shadedLuminance, const in float fogAlpha) {
    float a = max(fogAlpha, 0.001);
    // undo the fog of the base image
    float l = uTransparentBackground ? baseLuminance / a : (baseLuminance - luminance(uFogColor) * (1.0 - fogAlpha)) / a;
    return clamp(l / max(shadedLuminance, 0.001), 0.0, 1.0);
}

float kindAt(const in vec4 m) {
    float c = 1.0 - m.r;
    return c < 0.25 ? -1.0 : (m.b - m.r) / c;
}
float resolveKind(const in float k, const in vec4 n) {
    if (abs(k - 0.5) > 0.33) return k;
    if (max(max(n.x, n.y), max(n.z, n.w)) > 0.83) return 1.0;
    return any(lessThan(abs(n - 0.08), vec4(0.09))) ? 0.0 : k;
}

#ifdef dMarkingOccluderEdges
// the hidden share of a marked sample (the mask's green recovered from its coverage, its opacity's quarter undone)
float hiddenAt(const in vec4 m) {
    return clamp(((m.g - m.r) / max(1.0 - m.r, 0.001) - 0.25) * 2.0, 0.0, 1.0);
}
#endif

#ifdef dMarkingCloseGaps
float coverageAt(const in vec2 coords) {
    return 1.0 - texture2D(tMaskTexture, bounded(coords)).r;
}
// whether marked coverage lies within two \`d\` steps on both sides of \`coords\` (half covered counts)
float bridged(const in vec2 coords, const in vec2 d) {
    float before = max(coverageAt(coords - d), coverageAt(coords - 2.0 * d));
    float after = max(coverageAt(coords + d), coverageAt(coords + 2.0 * d));
    return clamp(2.0 * min(before, after), 0.0, 1.0);
}
// the coverage at \`coords\` closed: a gap narrower than the edge (\`d\` its half) is covered
float closedAt(const in vec2 coords, const in float c, const in vec4 d) {
    return max(c, max(bridged(coords, d.xy), bridged(coords, d.zw)));
}
#endif

// edge of the marked regions at \`coords\` (alpha 0 if none): the mask is antialiased, so the coverage can be taken from
// single texels, \`uEdgeScale\` texels apart; closed (\`closedAt\`) with \`dMarkingCloseGaps\`; with
// \`dMarkingOccluderEdges\`, also where both samples are marked and one hidden (an unmarked occluder crosses the mark);
// rgb: hidden, outer (the mask), kind
vec4 getEdge(const in vec2 coords) {
    vec4 offset = vec4(uEdgeScale, 0.0, 0.0, uEdgeScale) * vec4(uTexSizeInv, uTexSizeInv);

    vec4 m1 = texture2D(tMaskTexture, bounded(coords + offset.xy));
    vec4 m2 = texture2D(tMaskTexture, bounded(coords - offset.xy));
    vec4 m3 = texture2D(tMaskTexture, bounded(coords + offset.yw));
    vec4 m4 = texture2D(tMaskTexture, bounded(coords - offset.yw));

    #if defined(dMarkingCloseGaps) || defined(dMarkingOccluderEdges)
        vec4 c = 1.0 - vec4(m1.r, m2.r, m3.r, m4.r);
        float edge = max(abs(c.x - c.y), abs(c.z - c.w));
        #ifdef dMarkingCloseGaps
            if (edge > 0.0) {
                vec4 closed = vec4(closedAt(coords + offset.xy, c.x, offset), closedAt(coords - offset.xy, c.y, offset), closedAt(coords + offset.yw, c.z, offset), closedAt(coords - offset.yw, c.w, offset));
                edge = max(abs(closed.x - closed.y), abs(closed.z - closed.w));
            }
        #endif
        #ifdef dMarkingOccluderEdges
            vec4 h = vec4(hiddenAt(m1), hiddenAt(m2), hiddenAt(m3), hiddenAt(m4));
            float occX = abs(h.x - h.y) * min(c.x, c.y);
            float occY = abs(h.z - h.w) * min(c.z, c.w);
            float occ = max(occX, occY);
            if (edge <= 0.0 && occ <= 0.0) return vec4(0.0);
            if (occ > edge) {
                vec4 center = texture2D(tMaskTexture, coords);
                vec4 mv = occX >= occY ? (h.x < h.y ? m1 : m2) : (h.z < h.w ? m3 : m4);
                vec3 visible = clamp((mv.gba - mv.r) / max(1.0 - mv.r, 0.001), 0.0, 1.0);
                return vec4(0.0, max(center.r, hiddenAt(center)), resolveKind(visible.y, vec4(kindAt(m1), kindAt(m2), kindAt(m3), kindAt(m4))), occ * visible.z);
            }
        #else
            if (edge <= 0.0) return vec4(0.0);
        #endif
    #else
        float edge = max(abs(m1.r - m2.r), abs(m3.r - m4.r));
        if (edge <= 0.0) return vec4(0.0);
    #endif

    // the sample covering the most of the marked region, mask values are 0.0 where marked
    vec4 mx = m1.r < m2.r ? m1 : m2;
    vec4 my = m3.r < m4.r ? m3 : m4;
    vec4 m = mx.r < my.r ? mx : my;

    // the samples average marked and unmarked texels and unmarked ones are 1.0 in every channel,
    // so the values of the marked texels can be recovered from how much they are covered
    vec3 marked = clamp((m.gba - m.r) / max(1.0 - m.r, 0.001), 0.0, 1.0);

    float visibility = marked.x > 0.5 ? 1.0 : 0.0;
    float mask = texture2D(tMaskTexture, coords).r;
    float fogAlpha = marked.z;
    return vec4(visibility, mask, resolveKind(marked.y, vec4(kindAt(m1), kindAt(m2), kindAt(m3), kindAt(m4))), edge * fogAlpha);
}

void main() {
    vec2 coords = gl_FragCoord.xy * uTexSizeInv;

    // coverage of the visible unmarked geometry, see dim.frag
    float dimCoverage = 0.0;
    float dimFogAlpha = 1.0;
    if (uDimStrength > 0.0) {
        vec4 d = texture2D(tDimTexture, coords);
        dimCoverage = d.r;
        dimFogAlpha = d.r / max(d.g, 0.001);
    }

    // solid fill covering the interior of marked regions, sampled directly from the mask
    vec3 fillRgb = vec3(0.0);
    float fillAlpha = 0.0;
    float fillOpacity = 1.0;
    float fillFogAlpha = 1.0;
    if (uHighlightFillStrength > 0.0 || uSelectFillStrength > 0.0) {
        vec4 m = texture2D(tMaskTexture, coords);
        float coverage = 1.0 - m.r;
        if (coverage > 0.0) {
            vec3 marked = clamp((m.gba - m.r) / max(coverage, 0.001), 0.0, 1.0);
            if (abs(marked.y - 0.5) < 0.33) {
                vec3 o = vec3(uTexSizeInv, 0.0);
                marked.y = resolveKind(marked.y, vec4(kindAt(texture2D(tMaskTexture, bounded(coords + o.xz))), kindAt(texture2D(tMaskTexture, bounded(coords - o.xz))), kindAt(texture2D(tMaskTexture, bounded(coords + o.zy))), kindAt(texture2D(tMaskTexture, bounded(coords - o.zy)))));
            }
            fillRgb = marked.y > 0.83 ? uHighlightFillColor : marked.y > 0.5 ? uMarkPrimaryFillColor : marked.y > 0.17 ? uMarkSecondaryFillColor : uSelectFillColor;
            float fillStrength = marked.y > 0.17 ? uHighlightFillStrength : uSelectFillStrength;
            fillFogAlpha = marked.z;
            // marked.x: 1.0 = hidden, 0.0 = visible; without depth test every marked texel reads as hidden
            float visibility = uDepthTest && marked.x > 0.5 ? 0.0 : 1.0;
            fillOpacity = unpackMarkingOpacity(marked.x);
            fillAlpha = coverage * fillStrength * visibility * fillFogAlpha * fillOpacity;
        }
    }

    // the front transparent layer, cleared to 0.0 (no alpha) where there is none: a fill below full opacity is of a
    // transparent fragment, the fill of opaque geometry is seen through the layer; an unmarked layer is dimmed by its
    // alpha, the opaque share behind it by what it lets through
    float layerAlpha = 0.0;
    float layerDepth = 0.0;
    if (uHasTransparentDepth && (uDimStrength > 0.0 || fillAlpha > 0.0)) {
        vec2 layer = unpackRGBAToDepthWithAlpha(texture2D(tTransparentDepth, coords));
        layerDepth = layer.x;
        layerAlpha = layer.y;
    }
    bool fillOfLayer = fillOpacity < 0.98;
    float dimLayer = uDimStrength > 0.0 && !(fillAlpha > 0.0 && fillOfLayer) ? layerAlpha : 0.0;
    float dimOpaque = (1.0 - dimLayer) * dimCoverage;
    float dimWeight = dimLayer + dimOpaque;
    float dimAlpha = uDimStrength * dimWeight;
    if (!fillOfLayer) fillAlpha *= 1.0 - layerAlpha;

    // keep the shading of the image, so that blending toward the color does not wash it out
    vec3 dimRgb = uDimColor;
    if (dimAlpha > 0.0 || fillAlpha > 0.0) {
        #if defined(dMarkingShading_ssao)
            float occlusion = getOcclusion(coords);
            float occlusionLayer = dimLayer > 0.0 || fillOfLayer ? getOcclusionTransparent(coords, layerDepth) : 1.0;
            dimRgb = applyOcclusion(dimRgb, dimWeight > 0.0 ? (occlusionLayer * dimLayer + occlusion * dimOpaque) / dimWeight : occlusion, dimFogAlpha);
            fillRgb = applyOcclusion(fillRgb, fillOfLayer ? occlusionLayer : occlusion, fillFogAlpha);
        #elif defined(dMarkingShading_traced)
            float baseLuminance = luminance(texture2D(tBase, coords).rgb);
            #ifdef dShadedLinear
                // drawn in linear light, the base encoded: compared as the base is
                float shadedLuminance = luminance(linearTosRGB(texture2D(tShaded, coords)).rgb);
            #else
                float shadedLuminance = luminance(texture2D(tShaded, coords).rgb);
            #endif
            dimRgb *= getTracedShading(baseLuminance, shadedLuminance, dimFogAlpha);
            fillRgb *= getTracedShading(baseLuminance, shadedLuminance, fillFogAlpha);
        #endif
    }

    vec4 e = getEdge(coords);
    vec3 edgeRgb = vec3(0.0);
    float edgeAlpha = 0.0;
    if (e.a > 0.0) {
        vec3 edgeValue = e.rgb;
        edgeRgb = edgeValue.z > 0.83 ? uHighlightEdgeColor : edgeValue.z > 0.5 ? uMarkPrimaryEdgeColor : edgeValue.z > 0.17 ? uMarkSecondaryEdgeColor : uSelectEdgeColor;
        edgeRgb = edgeValue.y > 0.5 ? edgeRgb : edgeRgb * uInnerEdgeFactor;
        edgeAlpha = (edgeValue.x > 0.5 ? uGhostEdgeStrength : 1.0) * e.a;
        edgeAlpha *= edgeValue.z > 0.17 ? uHighlightEdgeStrength : uSelectEdgeStrength;
    }

    // premultiplied, so that partially covered pixels are not weighted by alpha twice; dim, fill, edge from bottom to top
    vec3 rgb = fillRgb * fillAlpha + dimRgb * dimAlpha * (1.0 - fillAlpha);
    float alpha = fillAlpha + dimAlpha * (1.0 - fillAlpha);
    gl_FragColor.rgb = edgeRgb * edgeAlpha + rgb * (1.0 - edgeAlpha);
    gl_FragColor.a = edgeAlpha + alpha * (1.0 - edgeAlpha);
}
`;
