/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MeanSiteColorEntry, SiteColorSource } from '../../../renderable/site-color.js';

/**
 * An object's colors by group (`SiteColorSchema`) over `out.vColor`, not for palette colors (indices, not colors).
 * Expects `out.vColor` and `groupIndex` (`assign_varyings_wgsl`); by type, merged, `tableBase` its table's first texel,
 * for `siteType` the site (`site`), and `whole` where the vertex is of the target, not of a group of it: its first entry
 * by the group's type, their mean (`MeanSiteColorEntry`)
 */
const siteColorBlock = (tableBase: string, whole: string, body: string) => /* wgsl */ `
#if defined(dSiteColor_siteType) || defined(dSiteColor_group) || defined(dSiteColor_groupType) || defined(dSiteColor_list)
#if defined(dColorType_texture) && !defined(dUsePalette)
#if defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)
    {
        #if defined(dSiteColor_group)
            let siteColorBase = 0;
            let siteColorEntry = groupIndex;
        #elif !defined(dSiteColor_list)
            #if defined(dSegmented)
                let siteColorBase = ${tableBase};
            #else
                let siteColorBase = 0;
            #endif
            #if defined(dSiteColor_siteType)
                let siteColorEntry = i32(site.w);
            #else
                let siteColorEntry = select(i32(read_tSiteType(groupIndex * 2).r * 255.0 + 0.5) +
                    256 * i32(read_tSiteType(groupIndex * 2 + 1).r * 255.0 + 0.5), ${MeanSiteColorEntry}, ${whole});
            #endif
        #endif
        ${body}
    }
#endif
#endif
#endif
`;

/**
 * The levels of color (`dSiteColorLevels`), the farthest first, each over the next where the Å a pixel covers is below
 * its end, mixed over a share of it: a level by group by the vertex's distance from the camera plane, as `fadeLodAt`;
 * one by the list (`dSiteColorList`) by the copy's, its sphere's center placed by `transform` (as
 * `lod_instance_distance_wgsl`), so a copy changes whole. What alpha
 * tells: `getSiteColorAlpha`. Expects `out.vModelPosition`
 */
const siteColorLevels = (transform: string) => /* wgsl */ `
        let siteColorScale = uGlobal.uLayerScale / uGlobal.uModelScale;
        let siteColorSize = (dot(uGlobal.uCameraPlane.xyz, out.vModelPosition) + uGlobal.uCameraPlane.w) * siteColorScale;
        #if !defined(dSiteColorList_off)
            let siteColorCenter = (uGlobal.uModel * (uObject.uObjectTransform *
                (${transform} * vec4<f32>(invariantBoundingSphere(in).xyz, 1.0)))).xyz;
            let copyColorSize = (dot(uGlobal.uCameraPlane.xyz, siteColorCenter) + uGlobal.uCameraPlane.w) * siteColorScale;
            #if defined(dSegmented)
                let targetColorBase = i32(in.aSegment.w) * dTargetColorLevels;
            #else
                let targetColorBase = 0;
            #endif
        #endif
        let siteColorHalf = max(uMaterial.uSiteColorRange.x * 0.5, 1e-4);
        let ownColor = out.vColor.rgb;
        for (var i = dSiteColorLevels - 1; i >= 0; i -= 1) {
            let end = uMaterial.uSiteColorEnds[i];
            #if defined(dSiteColorList_off)
                let levelSize = siteColorSize;
            #else
                let source = i32(uMaterial.uSiteColorSources[i]);
                let levelSize = select(copyColorSize, siteColorSize, source < ${SiteColorSource.Target});
            #endif
            if (levelSize < end * (1.0 + siteColorHalf)) {
                #if defined(dSiteColorList_off)
                    let c = read_tSiteColor(siteColorBase + siteColorEntry * dSiteColorGroups + i);
                #else
                    var c = vec4<f32>(0.0);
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
                            c = read_tCopyColor(i32(in.aInstance) * dCopyColorLevels + source - ${SiteColorSource.Copy});
                        }
                    #endif
                #endif
                let t = 1.0 - smoothstep(end * (1.0 - siteColorHalf), end * (1.0 + siteColorHalf), levelSize);
                // the share of the level's color, the rest the particle's own from half on, else the next level's
                let isOwn = c.a > 0.5;
                let share = c.a * (255.0 / 127.0) - select(0.0, 128.0 / 127.0, isOwn);
                let levelColor = mix(select(out.vColor.rgb, ownColor, isOwn), c.rgb, share);
                out.vColor = vec4<f32>(mix(out.vColor.rgb, levelColor, t), out.vColor.w);
            }
        }`;

/** The levels of color of a mesh or a tube (`siteColorLevels`), its groups' mean where `whole` (its far octahedron) */
export const assign_level_color_wgsl = (tableBase: string, whole: string, transform: string) =>
  siteColorBlock(tableBase, whole, siteColorLevels(transform));

/**
 * The spheres' colors by group: levels (`siteColorLevels`), or one (`dSiteColorLevels` 0) by the sphere's radius on
 * screen in CSS pixels (as the levels of detail measure it): from none at `uSiteColorRange.x` to whole at `.y`. Expects
 * `radius` and `mvPosition` too. The radius without `instanceScale` (the instance's: a coarse level's
 * particles drawn up to 63 times larger to fill a far copy's space, their atoms not near by that) and without
 * `lodFactor` (the level of detail's: a level's fewer spheres drawn larger, their atoms not)
 */
export const assign_site_color_wgsl = (
  tableBase: string,
  instanceScale: string,
  lodFactor: string,
  transform: string,
) =>
  siteColorBlock(
    tableBase,
    'false',
    /* wgsl */ `#if dSiteColorLevels != 0${siteColorLevels(transform)}
        #else
        let siteColorDepth = select(max(-mvPosition.z, uGlobal.uNear), 1.0, uGlobal.uIsOrtho == 1.0);
        let siteColorRadius = radius / max(${instanceScale} * ${lodFactor}, 1e-6);
        let siteColorPixels = siteColorRadius * uGlobal.uProjection[1][1] * 0.5 * uGlobal.uDrawnCssHeight / siteColorDepth;
        let siteColorRange = uMaterial.uSiteColorRange;
        let siteColorT = smoothstep(siteColorRange.x, max(siteColorRange.y, siteColorRange.x + 0.001), siteColorPixels);
        if (siteColorT > 0.0) {
            let siteColor = read_tSiteColor(siteColorBase + siteColorEntry);
            out.vColor = vec4<f32>(mix(out.vColor.rgb, siteColor.rgb, siteColorT * siteColor.a), out.vColor.w);
        }
        #endif`,
  );
