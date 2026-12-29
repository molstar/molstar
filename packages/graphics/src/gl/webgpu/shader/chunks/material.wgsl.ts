/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { level_dither_wgsl } from './level-dither.wgsl.js';
import { texture_sample_wgsl } from './quad.wgsl.js';

/** Functions of the fragment chunks below */
export const material_functions_wgsl = /* wgsl */ `
${level_dither_wgsl}
#if defined(dUsePalette)
    ${texture_sample_wgsl('tPalette')}
#endif
#if defined(dXrayShaded)
    fn calcXrayShadedAlpha(alpha: f32, normal: vec3<f32>) -> f32 {
        let d = abs(dot(normal, vec3<f32>(0.0, 0.0, 1.0)));
        // d^falloff, at the silhouette (d = 0) its limit: WGSL's pow is undefined at 0 (log2), as GLSL's for y = 0
        let falloff = uGlobal.uXrayEdgeFalloff;
        let p = select(select(0.0, 1.0, falloff == 0.0), pow(d, falloff), d > 0.0);
        #if defined(dXrayShaded_on)
            let a = alpha * (1.0 - p);
        #else
            let a = alpha * p;
        #endif
        return clamp(a, 0.001, 0.999);
    }
#endif

/**
 * The levels' debug tint of level \`level\` (\`uDebugLevels\`): red for level 0 through orange, yellow, green and cyan to
 * blue for level 5 and coarser, a level between two (a fraction) between their hues
 */
fn levelTintColor(level: f32) -> vec3<f32> {
    let h = clamp(level, 0.0, 5.0) / 5.0 * (2.0 / 3.0);
    return clamp(abs(fract(vec3<f32>(h) + vec3<f32>(1.0, 2.0 / 3.0, 1.0 / 3.0)) * 6.0 - 3.0) - 1.0, vec3<f32>(0.0),
        vec3<f32>(1.0));
}

/** The 4x4 ordered dither's threshold of a fragment; coordinates with a bottom-left origin as on WebGL */
fn ditherThreshold(position: vec4<f32>) -> f32 {
    // in the frame's pixels (uFrameRect): a tile of an image dithers as the whole frame
    return ditherThresholdAt(vec2<f32>(position.x, uGlobal.uDrawingBufferSize.y - position.y) + uGlobal.uFrameRect.xy + uGlobal.uViewOffset * 0.25);
}

/**
 * Whether a fragment of an instance between two levels of detail is the other level's (\`vLevelFade\`,
 * \`cull_level_instance_wgsl\`, \`isOtherLevel\`): the coarser level's below one threshold, the finer's from it on, so
 * every pixel once
 */
fn fadeLevel(position: vec4<f32>, fade: f32) -> bool {
    if (fade == 0.0) {
        return false;
    }
    return isOtherLevel(ditherThreshold(position), fade);
}

/**
 * Dithered fade at the object's own range (\`uLodRange\`: min, max, overlap, w whether by size on screen, \`LodUnit\`;
 * with levels too, whose draws' \`uLod\` are their own), only where it has one (\`dLodFade\`), at the fragment's
 * distance; coordinates with a bottom-left origin as on WebGL. Fading in over the overlap after its min it is a band's
 * coarser side, fading out before its max the finer side (\`isOtherLevel\`, a share by the same curve): where one
 * object's max less the overlap is another's min, with the same overlap, the two keep complementary pixels, each drawn
 * by one. No max where it is 0
 */
fn fadeLod(position: vec4<f32>, modelPosition: vec3<f32>) -> bool {
    let plane = uGlobal.uCameraPlane;
    return fadeLodAt(position, (dot(plane.xyz, modelPosition) + plane.w) / uGlobal.uModelScale);
}

/**
 * \`fadeLod\` at distance \`d\` (unscaled, as the culls'): the fragment's, or its instance's where the object fades by
 * its instances (\`dLodFadeInstance\`, \`lod_instance_distance_wgsl\`: its visuals at one distance alike)
 */
fn fadeLodAt(position: vec4<f32>, distance: f32) -> bool {
    #if defined(dLodFade)
    let lod = uObject.uLodRange;
    if (lod.x == 0.0 && lod.y == 0.0) {
        return false;
    }
    let bounded = lod.y > 0.0;
    // by size on screen the overlap a share of each boundary (\`getLodFadeWidths\`)
    let screen = lod.w != 0.0;
    let d = select(distance, distance * uGlobal.uLayerScale, screen);
    if (d < lod.x || (bounded && d > lod.y)) {
        return true;
    }
    if (lod.z <= 0.0) {
        return false;
    }
    let fadeIn = select(lod.z, max(lod.x, 0.0) * (lod.z / (1.0 - lod.z * 0.5)), screen);
    let fadeOut = select(lod.z, lod.y * (lod.z / (1.0 + lod.z * 0.5)), screen);
    let at = ditherThreshold(position);
    if (d < lod.x + fadeIn && isOtherLevel(at, 1.0 + smoothstep(lod.x, lod.x + fadeIn, d))) {
        return true;
    }
    return bounded && d > lod.y - fadeOut && isOtherLevel(at, -1.0 - smoothstep(lod.y - fadeOut, lod.y, d));
    #else
    return false;
    #endif
}
`;

/**
 * \`marker\`, \`material\`, \`emissive\`, \`metalness\`, \`roughness\` and \`bumpiness\` from the uniforms and
 * varyings, with overpaint, substance, x-ray shading and transparency applied; expects \`in\` and, for x-ray
 * shading, \`normal\`
 */
export const assign_material_wgsl = /* wgsl */ `
    #if defined(dNeedsMarker)
        var marker = uObject.uMarker;
        if (uObject.uMarker == -1.0) {
            marker = floor(in.vMarkerClipping.x * 255.0 + 0.5);
        }
    #endif

    #if defined(dUsePalette)
        var material = vec4<f32>(sample_tPalette(vec2<f32>(in.vColor.w, 0.5)).rgb, uMaterial.uAlpha);
    #elif defined(dColorType_uniform)
        var material = vec4<f32>(uMaterial.uColor, uMaterial.uAlpha);
    #else
        var material = vec4<f32>(in.vColor.rgb, uMaterial.uAlpha);
    #endif

    #if defined(dOverpaint)
        material = vec4<f32>(mix(material.rgb, in.vOverpaint.rgb, in.vOverpaint.a), material.a);
    #endif

    // the colour in linear light (\`dLinearColor\`): decoded once it is final
    #if defined(dLinearColor)
        material = vec4<f32>(sRGBToLinear3(material.rgb), material.a);
    #endif

    var emissive = uMaterial.uEmissive;
    #if defined(dEmissive)
        emissive += in.vTransparencyEmissive.y;
    #endif

    var metalness = uMaterial.uMetalness;
    var roughness = uMaterial.uRoughness;
    var bumpiness = uMaterial.uBumpiness;
    #if defined(dSubstance)
        let sf = clamp(in.vSubstance.a, 0.0, 0.99); // clamp to avoid artifacts
        metalness = mix(metalness, in.vSubstance.r, sf);
        roughness = mix(roughness, in.vSubstance.g, sf);
        bumpiness = mix(bumpiness, in.vSubstance.b, sf);
    #endif

    #if defined(dXrayShaded)
        material.a = calcXrayShadedAlpha(material.a, normal);
    #endif

    #if defined(dTransparency)
        var ta = 1.0 - in.vTransparencyEmissive.x;
        if (in.vTransparencyEmissive.x < 0.09) {
            ta = 1.0; // hard cutoff looks better
        }
        #if defined(dRenderVariant_pick)
            if (ta * uMaterial.uAlpha < uGlobal.uPickingAlphaThreshold) {
                discard; // ignore so the element below can be picked
            }
        #else
            material.a *= ta;
        #endif
    #endif
`;

/**
 * The overlay's occlusion (`dOverlay`): a fragment behind the scene's opaque depth (`tDepth`), or behind its front
 * transparent layer (`tDepthAlpha`) where that is opaque enough to be picked, has its alpha multiplied by
 * `uOccludedAlpha`; in picking it is dropped where that alpha is below the picking threshold, so that the scene keeps
 * the pick. Compared in view space, the overlay has near and far planes of its own (`uOccluderNear`, `uOccluderFar`
 * are the scene's). The depth is read at the fragment's place relative to the target (the pick targets are smaller).
 * Expects `material` and `fragmentDepth`.
 */
export const apply_occlusion_wgsl = /* wgsl */ `
#if defined(dOverlay) && (defined(dRenderVariant_color) || defined(dRenderVariant_pick) || defined(dRenderVariant_depth))
    if (uMaterial.uOccludedAlpha < 1.0) {
        let occluderSize = vec2<i32>(textureDimensions(tDepth));
        let occluderCoord = vec2<i32>(in.position.xy / uGlobal.uDrawingBufferSize * vec2<f32>(occluderSize));
        let occluderDepth = textureLoad(tDepth, min(occluderCoord, occluderSize - 1), 0);
        let fragmentViewZ = depthToViewZ(uGlobal.uIsOrtho, fragmentDepth, uGlobal.uNear, uGlobal.uFar);
        let occluderViewZ = depthToViewZ(uGlobal.uIsOrtho, occluderDepth, uGlobal.uOccluderNear, uGlobal.uOccluderFar);
        // depth is reversed: 0 where the scene drew nothing
        // behind by more than a thousandth of the distance: a clip object's walls lie on the caps they cut
        let occlusionTolerance = 0.001 * abs(fragmentViewZ);
        var occluded = occluderDepth > 0.0 && fragmentViewZ < occluderViewZ - occlusionTolerance;
        // its front transparent surface, where that is opaque enough to be picked
        let occluderFrontSize = vec2<i32>(textureDimensions(tDepthAlpha));
        let occluderFrontCoord = vec2<i32>(in.position.xy / uGlobal.uDrawingBufferSize * vec2<f32>(occluderFrontSize));
        let occluderFront = unpackRGBAToDepthWithAlpha(textureLoad(tDepthAlpha, min(occluderFrontCoord, occluderFrontSize - 1), 0));
        if (occluderFront.y >= uGlobal.uPickingAlphaThreshold) {
            occluded = occluded || fragmentViewZ < depthToViewZ(uGlobal.uIsOrtho, occluderFront.x, uGlobal.uOccluderNear, uGlobal.uOccluderFar) - occlusionTolerance;
        }
        if (occluded) {
            #if defined(dRenderVariant_color)
                material.a *= uMaterial.uOccludedAlpha;
            #else
                if (uMaterial.uAlpha * uMaterial.uOccludedAlpha < uGlobal.uPickingAlphaThreshold) {
                    discard;
                }
            #endif
        }
    }
#endif
`;

/** Discards fragments of the other render mask and transparent back faces; expects \`interior\` */
export const check_transparency_wgsl = /* wgsl */ `
#if defined(dRenderVariant_color) || defined(dRenderVariant_tracing)
    #if defined(dTransparentBackfaces_off)
        if (interior && material.a < 1.0) {
            discard;
        }
    #elif defined(dTransparentBackfaces_opaque)
        if (interior) {
            material.a = 1.0;
        }
    #endif

    #if !defined(dXrayShaded)
        let renderMask = uGlobal.uRenderMask;
        if ((renderMask == MaskOpaque && material.a < 1.0) || (renderMask == MaskTransparent && material.a == 1.0)) {
            discard;
        }
    #endif
#elif defined(dRenderVariant_depth)
    #if defined(dTransparentBackfaces_off)
        if (interior && uGlobal.uDepthBack == 0u && uGlobal.uRenderMask != MaskOpaque) {
            discard;
        }
    #endif
#elif defined(dRenderVariant_marking)
    #if defined(dTransparentBackfaces_off)
        if (interior && material.a < 1.0) {
            material.a = 0.0;
        }
    #elif defined(dTransparentBackfaces_opaque)
        if (interior) {
            material.a = 1.0;
        }
    #endif
#endif
`;

/** Interior color and substance of back faces */
export const apply_interior_wgsl = /* wgsl */ `
    if (interior) {
        var interiorColor = uObject.uInteriorColor;
        #if defined(dLinearColor)
            interiorColor = vec4<f32>(sRGBToLinear3(interiorColor.rgb), interiorColor.a);
        #endif
        material = vec4<f32>(mix(material.rgb, interiorColor.rgb, interiorColor.a), material.a);
        let interiorSubstance = uObject.uInteriorSubstance;
        let isf = clamp(interiorSubstance.a, 0.0, 0.99); // clamp to avoid artifacts
        metalness = mix(metalness, interiorSubstance.r, isf);
        roughness = mix(roughness, interiorSubstance.g, isf);
        bumpiness = mix(bumpiness, interiorSubstance.b, isf);
        #if defined(dTransparentBackfaces_opaque)
            material.a = 1.0;
        #endif
    }
`;

/**
 * Lit (or unlit with \`dIgnoreLight\`) \`color\` with bump mapping (its noise only where an object may
 * have bumps: \`dBump\`, a substance layer) and exposure; expects \`normal\`, \`modelPosition\` and \`viewPosition\`.
 * The levels' debug tint (\`uDebugLevels\`) in place of the material's color, lit as it: a draw's level (\`uLodIndex\`),
 * the sphere raster's resolve its chunk's (\`rasterLevelIndex\`)
 */
export const apply_light_wgsl = /* wgsl */ `
    #if defined(dSphereResolve)
        let levelIndex = rasterLevelIndex;
    #else
        let levelIndex = uDraw.uLodIndex;
    #endif
    if (uGlobal.uDebugLevels != 0u && levelIndex >= 0.0) {
        material = vec4<f32>(levelTintColor(levelIndex), material.a);
    }
    #if defined(dBump) || defined(dSubstance)
        let bumpFrequency = uMaterial.uBumpFrequency;
        let bumpAmplitude = uMaterial.uBumpAmplitude;
        let hasBump = bumpFrequency > 0.0 && bumpAmplitude > 0.0 && bumpiness > 0.0;
    #endif
    #if defined(dIgnoreLight)
        #if defined(dBump) || defined(dSubstance)
            if (hasBump) {
                let bump = fbm(modelPosition * bumpFrequency) * bumpAmplitude * bumpiness - 0.5 * bumpAmplitude * bumpiness;
                material = vec4<f32>(material.rgb + bump, material.a);
            }
        #endif
        var color = vec4<f32>(material.rgb + material.rgb * emissive, material.a);
    #else
        #if defined(dBump) || defined(dSubstance)
            if (hasBump) {
                normal = perturbNormal(modelPosition, viewPosition, normal, bumpFrequency, (bumpAmplitude * bumpiness) / bumpFrequency);
            }
        #endif
        var color = applyLight(material, normal, viewPosition, metalness, roughness, emissive);
    #endif
    color = vec4<f32>(color.rgb * uGlobal.uExposure, color.a);
`;

/** Highlight, select and dim markers on \`color\`; expects \`marker\` */
export const apply_marker_wgsl = /* wgsl */ `
    #if defined(dColorMarker)
        let markK = markKind(marker, uGlobal.uMarkerPriority);
        if (markK >= 0.0) {
            let mc = markColor(markK);
            color = vec4<f32>(mix(color.rgb, mc.rgb, mc.a), color.a);
        } else if (uGlobal.uMarkerAverage > 0.0) {
            color = vec4<f32>(mix(color.rgb, uGlobal.uDimColor, uGlobal.uDimStrength), color.a);
        }
    #endif
`;

/** Fog on \`color\`, premultiplied for transparent backgrounds; expects \`fragmentDepth\` */
export const apply_fog_wgsl = /* wgsl */ `
    let preFogAlpha = color.a;
    let transparentBackground = uGlobal.uTransparentBackground != 0u;
    if (uGlobal.uFog != 0u) {
        let viewZ = depthToViewZ(uGlobal.uIsOrtho, fragmentDepth, uGlobal.uNear, uGlobal.uFar);
        let fogFactor = smoothstep(uGlobal.uFogNear, uGlobal.uFogFar, abs(viewZ));
        let fogAlpha = (1.0 - fogFactor) * color.a;
        if (!transparentBackground) {
            if (color.a < 1.0) {
                // transparent objects are blended with background color
                color.a = fogAlpha;
            } else {
                // mix opaque objects with background color
                color = vec4<f32>(mix(color.rgb, uGlobal.uFogColor, fogFactor), color.a);
            }
        } else {
            #if defined(dRenderVariant_colorDpoit)
                if (color.a < 1.0) {
                    // transparent objects are blended with background color
                    color.a = fogAlpha;
                } else {
                    // opaque objects need to be pre-multiplied alpha
                    color = vec4<f32>(color.rgb * fogAlpha, fogAlpha);
                }
            #else
                // pre-multiplied alpha expected for transparent background
                color = vec4<f32>(color.rgb * fogAlpha, fogAlpha);
            #endif
        }
    } else if (transparentBackground) {
        #if !defined(dRenderVariant_colorDpoit)
            // pre-multiplied alpha expected for transparent background
            color = vec4<f32>(color.rgb * color.a, color.a);
        #endif
    }
`;

/** Highlight, select and dim markers and fog on \`color\`; expects \`marker\` and \`fragmentDepth\` */
export const apply_marker_fog_wgsl = apply_marker_wgsl + apply_fog_wgsl;

/**
 * The instance's distance for its fade (\`LodFadeBy\` instance, \`dLodFadeInstance\`), in the vertex stage: its
 * bounding sphere's center placed by \`transform\` (the instance's), the object's transient transform and the model,
 * unscaled as the fragments' (\`fadeLod\`). Every fragment of the instance fades by it (\`fade_lod_wgsl\`), so two
 * objects drawing it hand over by its distance alike, each pixel by one, not each fragment by its own depth
 */
export const lod_instance_distance_wgsl = (transform: string) => /* wgsl */ `
    #if defined(dLodFadeInstance)
        let lodSphere = invariantBoundingSphere(in);
        let lodCenter = (uGlobal.uModel * (uObject.uObjectTransform * (${transform} * vec4<f32>(lodSphere.xyz, 1.0)))).xyz;
        out.vLodDistance = (dot(uGlobal.uCameraPlane.xyz, lodCenter) + uGlobal.uCameraPlane.w) / uGlobal.uModelScale;
    #endif
`;

/** Whether a fragment is dropped by the lod fade (\`fadeLod\`): by its instance's distance where the object fades by them */
export const fade_lod_wgsl = (position: string, modelPosition: string) => /* wgsl */ `
    #if defined(dLodFadeInstance)
        let lodFaded = fadeLodAt(${position}, in.vLodDistance);
    #else
        let lodFaded = fadeLod(${position}, ${modelPosition});
    #endif
`;

/** The vertex output of the instance's distance (\`lod_instance_distance_wgsl\`) at \`location\` */
export const lod_instance_output_wgsl = (location: number) => `
    #if defined(dLodFadeInstance)
        @location(${location}) @interpolate(flat) vLodDistance: f32,
    #endif`;
