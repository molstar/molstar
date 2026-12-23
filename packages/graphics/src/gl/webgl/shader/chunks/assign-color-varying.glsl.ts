/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

export const assign_color_varying = `
#if !defined(vertexInstanceIndex)
    // an object's own data per vertex and instance: its instances' its vertex count apart (merged: by the segment's
    // offset, \`common_vert_params\`)
    #define vertexInstanceIndex(inst, vid) (int(inst) * uVertexCount + int(vid))
#endif
#if defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)
    #if defined(dColorType_texture)
        // the texture's index by the color type (\`ColorTypeIndex\`): instance, group, groupInstance, vertex,
        // vertexInstance
        int colorIndex = int(aInstance);
        if (uColorIndexType == 1) {
            colorIndex = groupIndex(group);
        } else if (uColorIndexType == 2) {
            colorIndex = groupInstanceIndex(aInstance, group);
        } else if (uColorIndexType == 3) {
            colorIndex = vertexId;
        } else if (uColorIndexType == 4) {
            colorIndex = vertexInstanceIndex(aInstance, vertexId);
        } else if (uColorIndexType == 5) {
            // the object's texel: merged, its segment's
            #if defined(dSegmented)
                colorIndex = int(aSegment.w);
            #else
                colorIndex = 0;
            #endif
        }
        #if defined(dDualColor)
            // two colors per group, except for color mode 2 (cylinders: \`colorMode\` of the cylinder)
            bool dualColor = uColorIndexType == 1 || uColorIndexType == 2;
            vec4 color2;
            if (dualColor && colorMode != 2.0) {
                vColor.rgb = read_tColor(colorIndex * 2).rgb;
                color2.rgb = read_tColor(colorIndex * 2 + 1).rgb;
            } else {
                vColor.rgb = read_tColor(colorIndex).rgb;
            }
        #else
            vColor.rgb = read_tColor(colorIndex).rgb;
        #endif
    #elif defined(dColorType_grid)
        // the local position (volume) or the model position (volumeInstance), see \`ColorTypeIndex\`; a mesh's as made
        // (without its level's offset, \`assign_position\`)
        #if defined(dGeometryType_mesh) || defined(dGeometryType_textureMesh)
            vec3 cgridSource = uColorIndexType == 1 ? gridModelPosition : position - levelMove;
        #else
            vec3 cgridSource = uColorIndexType == 1 ? gridModelPosition : position;
        #endif
        vec3 cgridPos = (uColorGridTransform.w * (cgridSource - uColorGridTransform.xyz)) / uColorGridDim;
        vColor.rgb = texture3dFrom2dLinearCorners(tColorGrid, cgridPos, uColorGridDim, uColorGridTexDim).rgb;
    #endif

    #ifdef dUsePalette
        vPaletteV = ((vColor.r * 256.0 * 256.0 * 255.0 + vColor.g * 256.0 * 255.0 + vColor.b * 255.0) - 1.0) / PALETTE_SCALE;
    #endif

    #ifdef dOverpaint
        #if defined(dOverpaintType_texture)
            vOverpaint = read_tOverpaint(granularityIndex(aInstance, group));
        #elif defined(dOverpaintType_vertexInstance)
            vOverpaint = read_tOverpaint(vertexInstanceIndex(aInstance, vertexId));
        #elif defined(dOverpaintType_volumeInstance)
            vec3 ogridPos = (uOverpaintGridTransform.w * (gridModelPosition - uOverpaintGridTransform.xyz)) / uOverpaintGridDim;
            vOverpaint = texture3dFrom2dLinearCorners(tOverpaintGrid, ogridPos, uOverpaintGridDim, uOverpaintGridTexDim);
        #endif
        // an expanded instance's copy's own, where it has one (\`copyLayerOr\`)
        vOverpaint = copyLayerOr4(0, vOverpaint);

        // pre-mix to avoid darkening due to empty overpaint
        #ifdef dColorType_uniform
            vOverpaint.rgb = mix(uColor.rgb, vOverpaint.rgb, vOverpaint.a);
        #else
            vOverpaint.rgb = mix(vColor.rgb, vOverpaint.rgb, vOverpaint.a);
        #endif
        vOverpaint *= uOverpaintStrength;
    #endif

    #ifdef dEmissive
        #if defined(dEmissiveType_texture)
            vEmissive = read_tEmissive(granularityIndex(aInstance, group)).r;
        #elif defined(dEmissiveType_vertexInstance)
            vEmissive = read_tEmissive(vertexInstanceIndex(aInstance, vertexId)).r;
        #elif defined(dEmissiveType_volumeInstance)
            vec3 egridPos = (uEmissiveGridTransform.w * (gridModelPosition - uEmissiveGridTransform.xyz)) / uEmissiveGridDim;
            vEmissive = texture3dFrom2dLinearCorners(tEmissiveGrid, egridPos, uEmissiveGridDim, uEmissiveGridTexDim).r;
        #endif
        vEmissive = copyLayerOr1(3, vEmissive);
        vEmissive *= uEmissiveStrength;
    #endif

    #ifdef dSubstance
        #if defined(dSubstanceType_texture)
            vSubstance = read_tSubstance(granularityIndex(aInstance, group));
        #elif defined(dSubstanceType_vertexInstance)
            vSubstance = read_tSubstance(vertexInstanceIndex(aInstance, vertexId));
        #elif defined(dSubstanceType_volumeInstance)
            vec3 sgridPos = (uSubstanceGridTransform.w * (gridModelPosition - uSubstanceGridTransform.xyz)) / uSubstanceGridDim;
            vSubstance = texture3dFrom2dLinearCorners(tSubstanceGrid, sgridPos, uSubstanceGridDim, uSubstanceGridTexDim);
        #endif
        vSubstance = copyLayerOr4(4, vSubstance);

        // pre-mix to avoid artifacts due to empty substance
        vSubstance.rgb = mix(vec3(uMetalness, uRoughness, uBumpiness), vSubstance.rgb, vSubstance.a);
        vSubstance *= uSubstanceStrength;
    #endif
#elif defined(dRenderVariant_emissive)
    #ifdef dEmissive
        #if defined(dEmissiveType_texture)
            vEmissive = read_tEmissive(granularityIndex(aInstance, group)).r;
        #elif defined(dEmissiveType_vertexInstance)
            vEmissive = read_tEmissive(vertexInstanceIndex(aInstance, vertexId)).r;
        #elif defined(dEmissiveType_volumeInstance)
            vec3 egridPos = (uEmissiveGridTransform.w * (gridModelPosition - uEmissiveGridTransform.xyz)) / uEmissiveGridDim;
            vEmissive = texture3dFrom2dLinearCorners(tEmissiveGrid, egridPos, uEmissiveGridDim, uEmissiveGridTexDim).r;
        #endif
        vEmissive = copyLayerOr1(3, vEmissive);
        vEmissive *= uEmissiveStrength;
    #endif
#elif defined(dRenderVariant_pick)
    // an expanded object's instance picked by its draw slot (\`instance-expansion.ts\`), its pose's and its own
    #if defined(dInstanceExpansion)
        #define pickInstance expansionSlot
    #else
        #define pickInstance aInstance
    #endif
    #ifdef requiredDrawBuffers
        vObject = packPickId(uObjectId);
        vInstance = packPickId(pickInstance);
        vGroup = packPickId(group);
    #else
        if (uPickType == 1) {
            vColor = packPickId(uObjectId);
        } else if (uPickType == 2) {
            vColor = packPickId(pickInstance);
        } else {
            vColor = packPickId(group);
        }
    #endif
#endif

#ifdef dTransparency
    #if defined(dTransparencyType_texture)
        vTransparency = read_tTransparency(granularityIndex(aInstance, group)).r;
    #elif defined(dTransparencyType_vertexInstance)
        vTransparency = read_tTransparency(vertexInstanceIndex(aInstance, vertexId)).r;
    #elif defined(dTransparencyType_volumeInstance)
        vec3 tgridPos = (uTransparencyGridTransform.w * (gridModelPosition - uTransparencyGridTransform.xyz)) / uTransparencyGridDim;
        vTransparency = texture3dFrom2dLinearCorners(tTransparencyGrid, tgridPos, uTransparencyGridDim, uTransparencyGridTexDim).r;
    #endif
    vTransparency = copyLayerOr1(1, vTransparency);
    vTransparency *= uTransparencyStrength;
#endif
`;
