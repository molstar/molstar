/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SiteColorSource } from '../../../renderable/site-color.js';

/**
 * An object's colors by group (`SiteColorSchema`) over `vColor` (`assign_color_varying`), not for palette colors; by
 * type, merged, its table's first texel `aSegmentItem.w`, and for `siteType` the site (`site`). As WebGPU's
 * `site-color.wgsl.ts`
 */
const siteColorBlock = (body: string) => `
#if defined(dSiteColor_siteType) || defined(dSiteColor_group) || defined(dSiteColor_groupType) || defined(dSiteColor_list)
#if defined(dColorType_texture) && !defined(dUsePalette)
#if defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)
    {
        int siteColorBase = 0;
        #if !defined(dSiteColor_group) && !defined(dSiteColor_list) && defined(dSegmented)
            siteColorBase = int(aSegmentItem.w);
        #endif
        #if defined(dSiteColor_group)
            int siteColorEntry = groupIndex(group);
        #elif defined(dSiteColor_siteType)
            int siteColorEntry = int(site.w);
        #elif !defined(dSiteColor_list)
            int siteColorEntry = int(read_tSiteType(groupIndex(group) * 2).r * 255.0 + 0.5) +
                256 * int(read_tSiteType(groupIndex(group) * 2 + 1).r * 255.0 + 0.5);
        #endif
        ${body}
    }
#endif
#endif
#endif
`;

/**
 * The levels of color (`dSiteColorLevels`), the farthest first, each over the next where the Å a pixel covers is below
 * its end, mixed over a share of it: a level by group by the vertex's distance from the camera plane, one by the list
 * (`dSiteColorList`) by the copy's (its sphere's center placed by `transform`). Expects `vModelPosition`
 */
const siteColorLevels = (transform: string) => `
        float siteColorScale = uLayerScale / uModelScale;
        float siteColorSize = (dot(uCameraPlane.xyz, vModelPosition) + uCameraPlane.w) * siteColorScale;
        #if !defined(dSiteColorList_off)
            vec3 siteColorCenter = (uModel * (uObjectTransform * (${transform} * vec4(InvariantBoundingSphere.xyz, 1.0)))).xyz;
            float copyColorSize = (dot(uCameraPlane.xyz, siteColorCenter) + uCameraPlane.w) * siteColorScale;
            #if defined(dSegmented)
                int targetColorBase = int(aSegment.w) * dTargetColorLevels;
            #else
                int targetColorBase = 0;
            #endif
        #endif
        float siteColorHalf = max(uSiteColorRange.x * 0.5, 1e-4);
        vec3 ownColor = vColor.rgb;
        for (int i = dSiteColorLevels - 1; i >= 0; --i) {
            float end = uSiteColorEnds[i];
            #if defined(dSiteColorList_off)
                float levelSize = siteColorSize;
            #else
                int source = int(uSiteColorSources[i]);
                float levelSize = source < ${SiteColorSource.Target} ? siteColorSize : copyColorSize;
            #endif
            if (levelSize < end * (1.0 + siteColorHalf)) {
                #if defined(dSiteColorList_off)
                    vec4 c = read_tSiteColor(siteColorBase + siteColorEntry * dSiteColorGroups + i);
                #else
                    vec4 c = vec4(0.0);
                    #if !defined(dSiteColor_list)
                        if (source < ${SiteColorSource.Target}) {
                            c = read_tSiteColor(siteColorBase + siteColorEntry * dSiteColorGroups + source);
                        }
                    #endif
                    #if defined(dSiteColorList_target) || defined(dSiteColorList_both)
                        if (source >= ${SiteColorSource.Target} && source < ${SiteColorSource.Copy}) {
                            c = read_tTargetColor(targetColorBase + source - ${SiteColorSource.Target});
                        }
                    #endif
                    #if defined(dSiteColorList_copy) || defined(dSiteColorList_both)
                        if (source >= ${SiteColorSource.Copy}) {
                            c = read_tCopyColor(int(aInstance) * dCopyColorLevels + source - ${SiteColorSource.Copy});
                        }
                    #endif
                #endif
                float t = 1.0 - smoothstep(end * (1.0 - siteColorHalf), end * (1.0 + siteColorHalf), levelSize);
                // the share of the level's color, the rest the particle's own from half on, else the next level's
                bool isOwn = c.a > 0.5;
                float share = c.a * (255.0 / 127.0) - (isOwn ? 128.0 / 127.0 : 0.0);
                vec3 levelColor = mix(isOwn ? ownColor : vColor.rgb, c.rgb, share);
                vColor.rgb = mix(vColor.rgb, levelColor, t);
            }
        }`;

/** The levels of color of a mesh */
export const assign_level_color = siteColorBlock(siteColorLevels('transform'));

/**
 * The spheres' colors by group: levels, or one (`dSiteColorLevels` 0) by the sphere's radius on screen in CSS pixels
 * (as the levels of detail measure it): from none at `uSiteColorRange.x` to whole at `.y`. Expects `vSphere.w` the
 * radius, `lodFactor` (`assign_lod_factor`) and `mvPosition` too. The radius without the instance's scale (a coarse
 * level's particles drawn up to 63 times larger to fill a far copy's space, their atoms not near by that) and without
 * the level of detail's factor (a level's fewer spheres drawn larger, their atoms not)
 */
export const assign_site_color = siteColorBlock(`
        #if dSiteColorLevels != 0${siteColorLevels('applyTumble(aTransform)')}
        #else
        float siteColorDepth = uIsOrtho == 1.0 ? 1.0 : max(-mvPosition.z, uNear);
        float siteColorRadius = vSphere.w / max(length(aTransform[0].xyz) * lodFactor, 1e-6);
        float siteColorPixels = siteColorRadius * uProjection[1][1] * 0.5 * uDrawnCssHeight / siteColorDepth;
        float siteColorT = smoothstep(uSiteColorRange.x, max(uSiteColorRange.y, uSiteColorRange.x + 0.001), siteColorPixels);
        if (siteColorT > 0.0) {
            vec4 siteColor = read_tSiteColor(siteColorBase + siteColorEntry);
            vColor.rgb = mix(vColor.rgb, siteColor.rgb, siteColorT * siteColor.a);
        }
        #endif`);
