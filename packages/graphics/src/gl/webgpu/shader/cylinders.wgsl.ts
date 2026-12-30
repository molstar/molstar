/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { animation_wgsl, assign_wiggle_wgsl } from './chunks/animation.wgsl.js';
import { clip_flag_wgsl, clip_functions_wgsl, clip_instance_wgsl, clip_pixel_wgsl } from './chunks/clip.wgsl.js';
import { segment_wgsl } from './chunks/segment.wgsl.js';
import { common_wgsl } from './chunks/common.wgsl.js';
import { light_wgsl } from './chunks/light.wgsl.js';
import { round_normal_change_wgsl } from './chunks/environment-light.wgsl.js';
import {
  apply_interior_wgsl,
  apply_light_wgsl,
  apply_fog_wgsl,
  apply_marker_wgsl,
  assign_material_wgsl,
  apply_occlusion_wgsl,
  check_transparency_wgsl,
  material_functions_wgsl,
  fade_lod_wgsl,
  lod_instance_distance_wgsl,
  lod_instance_output_wgsl,
} from './chunks/material.wgsl.js';
import {
  depth_output_wgsl,
  dpoit_output_wgsl,
  emissive_output_wgsl,
  fragment_output_wgsl,
  marking_output_wgsl,
  pick_output_wgsl,
  tracing_output_wgsl,
  wboit_output_wgsl,
} from './chunks/output.wgsl.js';
import { MaxSiteTypes } from '../../renderable/site-color.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { read_from_texture_wgsl } from './chunks/read-from-texture.wgsl.js';
import { assign_site_color_wgsl } from './chunks/site-color.wgsl.js';
import {
  assign_lod_factor_wgsl,
  assign_size_wgsl,
  assign_varyings_wgsl,
  vertex_output_wgsl,
} from './chunks/varyings.wgsl.js';

/** The color by group of the vertex' cylinder (`out.vColor`), its group `groupIndex`, by its middle's distance */
const cylinder_site_color = assign_site_color_wgsl(
  'segmentSiteColorBase(in)',
  '1.0',
  '1.0',
  'applyTumble(aTransform, invariantBoundingSphere(in))',
);

/** Cylinder impostors: a quad per cylinder (`QuadIndexPattern`), ray-cylinder intersection per fragment */
export const cylinders_wgsl = /* wgsl */ `
${common_wgsl}
${read_from_texture_wgsl}
${animation_wgsl}
${light_wgsl}
${material_functions_wgsl}
${segment_wgsl}
${clip_functions_wgsl}
${packing_wgsl}

#if defined(dClipVariant_pixel) && defined(dClipObjects)
    #define dClipCylinder
#endif

// a stick between two balls: its half at the end of the color of the end's own group (\`tCylinder\`'s)
#if defined(dSecondGroup) && defined(dColorType_texture) && !defined(dUsePalette) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive))
    #define dEndColor
#endif
// colors mixed along the axis: by where the cylinder is hit
#if defined(dDualColor) && !defined(dSecondGroup) && defined(dColorType_texture) && !defined(dUsePalette) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive))
    #define dAxisColor
#endif

${vertex_output_wgsl(`    // the cylinder's start and size, end and cap, the same at every corner of its quad
    @location(9) @interpolate(flat) vCylinderStart: vec4<f32>,
    @location(10) @interpolate(flat) vCylinderEnd: vec4<f32>,
#if defined(dClipCylinder)
    // 1 where the clip objects may cut the cylinder (\`clipSphereClass\` of its bounding sphere): its clip tests
    // skipped if 0
    @location(11) @interpolate(flat) vClipSome: u32,
#endif
    ${lod_instance_output_wgsl(12)}
#if defined(dEndColor) || defined(dAxisColor)
    @location(13) @interpolate(flat) vEndColor: vec3<f32>,
#endif`)}

/** The fragment's \`vClipSome\`: the clip objects may cut its cylinder, else its clip tests are skipped */
var<private> clipSome: bool = true;

${fragment_output_wgsl('    @builtin(frag_depth) fragDepth: f32,')}

@vertex
fn vertexMain(in: VertexInput) -> VertexOutput {
    var out: VertexOutput;

    // the cylinder of the vertex (3 texels of \`tCylinder\`) and the corner of its quad (6 vertex ids per cylinder,
    // of them 0, 1, 2 and 4 drawn indexed)
    var item = i32(in.vertexIndex) / 6;
    #if defined(dSegmented) && defined(dItemClasses)
        // a class's draw (\`uIsoClass\`): a copy's from its member's first, those past the member's count not drawn
        if (uDraw.uIsoClass != 0) {
            let classItems = segmentClassItems(in);
            if (item >= classItems.x) {
                out.position = vec4<f32>(0.0, 0.0, 2.0, 1.0);
                return out;
            }
            item += classItems.y;
        }
    #endif
    let corner = i32(in.vertexIndex) % 6;
    // the data vertex ('vertex' color, size): the start for the corners at the start, else the end
    let atStart = corner == 0 || corner == 1 || corner == 3;
    let vertexId = item * 2 + select(1, 0, atStart);
    #if defined(dCylinderSites)
        // between two quantized centers: their groups, 32 bits each in two of 16
        #if defined(dSegmented)
            let siteOriginScale = segmentCylinderSites(in);
            let siteBase = segmentGroups(in).z;
        #else
            let siteOriginScale = vec4<f32>(uObject.uSiteOrigin, uObject.uSiteScale);
            let siteBase = 0;
        #endif
        let ends = vec4<i32>(read_tCylinderSites(item));
        let group = ends.y * 65536 + (ends.x & 0xffff);
        let endGroup = ends.w * 65536 + (ends.z & 0xffff);
        let startSite = read_tSite(siteBase + group);
        let endSite = read_tSite(siteBase + endGroup);
        let cylinderStart = vec4<f32>(siteOriginScale.xyz + startSite.xyz * siteOriginScale.w, 0.0);
        let cylinderEnd = vec4<f32>(siteOriginScale.xyz + endSite.xyz * siteOriginScale.w, 1.0);
        let cylinderFlags = vec4<f32>(3.0, 2.0, f32(endGroup), 0.0);
    #else
        let cylinderStart = read_tCylinder(item * 3); // start xyz, group
        let cylinderEnd = read_tCylinder(item * 3 + 1); // end xyz, radius scale
        let cylinderFlags = read_tCylinder(item * 3 + 2); // cap, color mode, the end's group, types (dSecondGroup)
        // an integer (\`rgb32f-i32\`)
        let group = readGroup_tCylinder(item * 3);
        let endGroup = i32(cylinderFlags.z);
    #endif
    let colorMode = cylinderFlags.y;
    // -1 or 1 along the axis and across it
    let mapping = vec2<f32>(
        select(1.0, -1.0, atStart),
        select(-1.0, 1.0, corner == 0 || corner == 2 || corner == 5),
    );
    #if defined(dSecondGroup)
        // the types of the two ends (\`Cylinders.siteTypes\`), as \`tSite\`'s: for sizes and colors by type
        #if defined(dCylinderSites)
            let site = vec4<f32>(0.0, 0.0, 0.0, startSite.w);
            let endType = endSite.w;
        #else
            let siteTypes = i32(cylinderFlags.w);
            let site = vec4<f32>(0.0, 0.0, 0.0, f32(siteTypes % ${MaxSiteTypes}));
            let endType = f32(siteTypes / ${MaxSiteTypes});
        #endif
        #if defined(dSegmented)
            let siteSizeIndex = segmentSizeBase(in) + i32(site.w);
        #else
            let siteSizeIndex = i32(site.w);
        #endif
    #endif
    ${assign_varyings_wgsl}
    #if defined(dEndColor) || defined(dAxisColor)
        // a color by data vertex: the start's and the end's, at every corner both
        let vertexColored = uObject.uColorIndexType == 3 || uObject.uColorIndexType == 4;
        var endBaseColor = out.vColor;
        if (vertexColored) {
            let startIndex = colorIndex - select(1, 0, atStart);
            out.vColor = vec4<f32>(read_tColor(startIndex).rgb, 1.0);
            endBaseColor = vec4<f32>(read_tColor(startIndex + 1).rgb, 1.0);
        }
    #endif
    ${assign_size_wgsl}
    #if defined(dCylinderSites) && !defined(dSizeType_uniform)
        // the thinner of the two
        if (uObject.uSizeIndexType == 5) {
            size = min(size, unpackSize(read_tSize(siteSizeIndex + i32(endType) - i32(site.w))) * uMaterial.uSizeFactor);
        }
    #endif

    let aTransform = affineTransform(in.aTransform0, in.aTransform1, in.aTransform2);
    let transform = applyTumble(aTransform, invariantBoundingSphere(in));
    ${assign_wiggle_wgsl}
    let wigStart = applyWiggle(cylinderStart.xyz, f32(group), wiggle);
    let wigEnd = applyWiggle(cylinderEnd.xyz, f32(group), wiggle);

    // the ends transformed, not the matrices multiplied first: the instance's transform, the object's transient one,
    // then the model
    let start = (uGlobal.uModel * (uObject.uObjectTransform * (transform * vec4<f32>(wigStart, 1.0)))).xyz;
    let end = (uGlobal.uModel * (uObject.uObjectTransform * (transform * vec4<f32>(wigEnd, 1.0)))).xyz;
    var vSize = size * cylinderEnd.w * uGlobal.uModelScale;
    out.vCylinderEnd = vec4<f32>(end, cylinderFlags.x);

    let modelPosition = (start + end) * 0.5;
    // drawn whole or not, and colored, by its middle's distance (as a sphere by its center's)
    out.vModelPosition = modelPosition;
    ${assign_lod_factor_wgsl}
    {
        let mvPosition = uGlobal.uView * vec4<f32>(modelPosition, 1.0);
        let radius = vSize;
        ${cylinder_site_color}
        #if defined(dEndColor)
            let startColor = out.vColor;
            out.vColor = endBaseColor;
            {
                let groupIndex = groupIndex + endGroup - group;
                let site = vec4<f32>(0.0, 0.0, 0.0, endType);
                ${cylinder_site_color}
            }
            out.vEndColor = out.vColor.rgb;
            out.vColor = startColor;
        #endif
    }
    // never thinner than some pixels (\`LodLevelsValue.minPixels\`), its color by its own size
    let leastRadius = select(
        uDraw.uLodOffset * (dot(uGlobal.uCameraPlane.xyz, modelPosition) + uGlobal.uCameraPlane.w) / uGlobal.uModelScale,
        -uDraw.uLodOffset,
        uDraw.uLodOffset < 0.0,
    );
    vSize = max(vSize, leastRadius * uGlobal.uModelScale);
    // nor, as lines, than one of the pass's own pixels (a canvas or a pick below full resolution)
    if (uDraw.uLodOffset != 0.0) {
        let depth = -(uGlobal.uView * vec4<f32>(modelPosition, 1.0)).z;
        vSize = max(vSize, select(depth, 1.0, uGlobal.uProjection[2][3] == 0.0) / (uGlobal.uProjection[1][1] * uGlobal.uViewport.w));
    }
    out.vCylinderStart = vec4<f32>(start, vSize);

    #if defined(dClipCylinder)
        // pixel clipping by the bounding sphere: a cylinder clipped whole moved out of [0, w], one not cut not tested
        // per fragment
        let halfLength = length(end - start) * 0.5;
        let boundingRadius = sqrt(halfLength * halfLength + vSize * vSize);
        // the ghost pass (\`uClipGhost\`): a cylinder whole by its center, kept where clipped, not tested per fragment
        var clipClass: u32;
        if (uGlobal.uClipGhost != 0u) {
            clipClass = select(2u, 0u, clipTest(modelPosition / uGlobal.uModelScale, clipFlag));
        } else {
            clipClass = clipSphereClass(modelPosition / uGlobal.uModelScale, boundingRadius / uGlobal.uModelScale, clipFlag);
        }
        out.vClipSome = select(0u, 1u, clipClass == 1u);
    #endif
    let camDir = -mix(normalize(modelPosition - uGlobal.uCameraPosition), uGlobal.uCameraDir, uGlobal.uIsOrtho);
    // the quad: across the view before the whole cylinder, as long and wide as it is from there, so in perspective it
    // covers all of it; \`across\` from its start to its end
    let axis = end - start;
    let axisLength = length(axis);
    let along = dot(axis, camDir);
    let lies = axis - along * camDir;
    let lieLength = length(lies);
    let steep = abs(along) / axisLength;
    var across: vec3<f32>;
    if (lieLength > 0.00001 * axisLength) {
        across = lies / lieLength;
    } else {
        // seen end on: any
        across = normalize(cross(camDir, select(vec3<f32>(0.0, 1.0, 0.0), vec3<f32>(1.0, 0.0, 0.0), abs(camDir.x) < 0.9)));
    }
    let left = cross(camDir, across);
    // a little more than it covers, for the rounding at its edges
    let halfAcross = (0.5 * lieLength + vSize * steep) * 1.002;
    let halfLeft = vSize * 1.002;
    let front = 0.5 * abs(along) + vSize * sqrt(max(0.0, 1.0 - steep * steep));

    let middle = uGlobal.uProjection * (uGlobal.uView * vec4<f32>(modelPosition, 1.0));
    let reach = 0.5 * axisLength + vSize;
    let reachW = reach * abs(uGlobal.uProjection[2].w);
    let reachXY = reach * vec2<f32>(
        abs(uGlobal.uProjection[0].x) + abs(uGlobal.uProjection[2].x),
        abs(uGlobal.uProjection[1].y) + abs(uGlobal.uProjection[2].y),
    ) + reachW;
    // no length, or out of the view by its bounding sphere: not drawn
    let outside = axisLength == 0.0 || middle.w < -reachW || any(abs(middle.xy) > middle.w + reachXY);

    let frontPosition = modelPosition + camDir * front;
    let toFront = frontPosition - uGlobal.uCameraPosition;
    // the view's own direction: \`uCameraDir\` is the target's, elsewhere than a headset looks
    let forward = -vec3<f32>(uGlobal.uView[0].z, uGlobal.uView[1].z, uGlobal.uView[2].z);
    let leastW = dot(toFront, forward) - halfAcross * abs(dot(across, forward)) - halfLeft * abs(dot(left, forward));
    if (uGlobal.uIsOrtho == 0.0 && (dot(toFront, camDir) >= 0.0 || leastW < 0.01 * uGlobal.uModelScale)) {
        // around, beside or right before the camera, where no quad before it is: the whole view
        let viewCorner = vec3<f32>(
            mapping.x * (1.0 + abs(uGlobal.uProjection[2].x)) / uGlobal.uProjection[0].x,
            mapping.y * (1.0 + abs(uGlobal.uProjection[2].y)) / uGlobal.uProjection[1].y,
            -1.0,
        );
        let viewRotation = mat3x3<f32>(uGlobal.uView[0].xyz, uGlobal.uView[1].xyz, uGlobal.uView[2].xyz);
        out.vModelPosition = uGlobal.uCameraPosition + viewCorner * viewRotation;
        out.vViewPosition = viewCorner;
        out.position = uGlobal.uProjection * vec4<f32>(viewCorner, 1.0);
        out.position.z = out.position.w;
    } else {
        out.vModelPosition = frontPosition + mapping.x * halfAcross * across + mapping.y * halfLeft * left;
        let mvPosition = uGlobal.uView * vec4<f32>(out.vModelPosition, 1.0);
        out.vViewPosition = mvPosition.xyz;
        out.position = uGlobal.uProjection * mvPosition;
        // in front of the near plane (clip z is reversed): onto it, to avoid clipping the quad; the fragment depth is
        // the impostor's
        if (out.position.z > out.position.w) {
            out.position.z = out.position.w;
        }
    }

    #if defined(dDualColor) && (defined(dRenderVariant_color) || defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)) && defined(dColorType_texture)
        // dual-color mixing (group color types)
        // - for colorMode between 0 and 1 use colorMode to interpolate
        // - for colorMode == 2 do nothing, i.e., use vColor
        // - for colorMode == 3 use position on cylinder axis to interpolate
        #if defined(dAxisColor)
            var endColor = select(out.vColor.rgb, endBaseColor.rgb, vertexColored);
        #else
            var endColor = out.vColor.rgb;
        #endif
        if (dualColor) {
            if (colorMode <= 1.0) {
                out.vColor = vec4<f32>(mix(out.vColor.rgb, color2, colorMode), out.vColor.a);
                endColor = out.vColor.rgb;
            } else if (colorMode == 3.0) {
                // the other color's half is another cylinder: at the end the middle of both
                endColor = mix(out.vColor.rgb, color2, 0.5);
            }
        }
        #if defined(dAxisColor)
            out.vEndColor = endColor;
        #endif
    #endif
    #if defined(dClipCylinder)
        if (clipClass == 2u) {
            out.position.z = 2.0 * out.position.w;
        }
    #endif
    if (lodCulled || outside) {
        out.position.z = 2.0 * out.position.w;
    }
    ${clip_instance_wgsl}
    ${lod_instance_distance_wgsl('transform')}
    return out;
}

struct CylinderHit {
    hit: bool,
    cameraNormal: vec3<f32>,
    interior: bool,
    modelPosition: vec3<f32>,
    viewPosition: vec3<f32>,
    depth: f32,
    /** on a clip cap of a solid interior, not tested by pixel clipping */
    isCap: bool,
};

fn cylinderHitAt(rayOrigin: vec3<f32>, rayDir: vec3<f32>, t: f32, cameraNormal: vec3<f32>, interior: bool) -> CylinderHit {
    var h: CylinderHit;
    h.cameraNormal = cameraNormal;
    h.interior = interior;
    h.modelPosition = rayOrigin + t * rayDir;
    h.viewPosition = (uGlobal.uView * vec4<f32>(h.modelPosition, 1.0)).xyz;
    h.depth = calcDepth(h.viewPosition);
    h.hit = h.depth < 1.0;
    h.isCap = false;
    return h;
}

/** Where the ray enters the cylinder, for the caps of solid interiors */
struct CylinderFront {
    t: f32,
    depth: f32,
    modelPosition: vec3<f32>,
    /** removed by a clip object */
    clipped: bool,
};

/** Whether a clip object removes \`modelPosition\` of the front */
fn isFrontClipped(modelPosition: vec3<f32>, clipFlag: i32) -> bool {
    #if defined(dClipCylinder)
        return clipSome && clipTest(modelPosition / uGlobal.uModelScale, clipFlag);
    #else
        return false;
    #endif
}

#if defined(dSolidInterior)
    /**
     * The interior hit, or where the front is cut away (by the near plane or a clip object), the cap there; a miss when
     * clip objects remove the whole segment
     */
    fn solidInteriorCap(hit: CylinderHit, rayOrigin: vec3<f32>, rayDir: vec3<f32>, t: f32, front: CylinderFront, radius: f32, clipFlag: i32) -> CylinderHit {
        var h = hit;
        let cameraRayOrigin = (uGlobal.uView * vec4<f32>(rayOrigin, 1.0)).xyz;
        let cameraRayDir = (uGlobal.uView * vec4<f32>(rayDir, 0.0)).xyz;
        let nearT = -(uGlobal.uNear + cameraRayOrigin.z) / cameraRayDir.z;
        let sNear = select(clamp((nearT - front.t) / (t - front.t), 0.0, 1.0), 0.0, front.depth < 1.0);
        #if defined(dClipCylinder)
            var sCap = sNear;
            if (clipSome && (front.clipped || front.depth >= 1.0)) {
                sCap = clipExit(front.modelPosition / uGlobal.uModelScale, h.modelPosition / uGlobal.uModelScale, sNear, clipFlag);
            }
            if (sCap < 0.0) {
                h.hit = false;
                return h;
            }
        #else
            let sCap = sNear;
        #endif
        if (sCap == sNear && front.depth >= 1.0) {
            h.depth = 1.0 - (0.0000002 / radius);
            h.cameraNormal = -rayDir;
            h.viewPosition = cameraRayOrigin + nearT * cameraRayDir;
            h.modelPosition = (uGlobal.uInvView * vec4<f32>(h.viewPosition, 1.0)).xyz;
        }
        #if defined(dClipCylinder)
            else if (front.clipped || front.depth >= 1.0) {
                h.modelPosition = mix(front.modelPosition, h.modelPosition, sCap);
                h.viewPosition = (uGlobal.uView * vec4<f32>(h.modelPosition, 1.0)).xyz;
                h.depth = calcDepth(h.viewPosition) - (0.0000002 / radius);
                h.cameraNormal = -clipNormal(h.modelPosition / uGlobal.uModelScale, clipFlag);
                h.isCap = true;
            }
        #endif
        return h;
    }

    /** The back-depth pass's far hit, its exit point moved towards the entry until a clip object no longer removes it */
    fn solidInteriorBackCap(hit: CylinderHit, entryPosition: vec3<f32>, clipFlag: i32) -> CylinderHit {
        var h = hit;
        #if defined(dClipCylinder)
            var s = 0.0;
            if (clipSome) {
                s = clipExit(h.modelPosition / uGlobal.uModelScale, entryPosition / uGlobal.uModelScale, 0.0, clipFlag);
            }
            if (s < 0.0) {
                h.hit = false;
                return h;
            }
            if (s > 0.0) {
                h.modelPosition = mix(h.modelPosition, entryPosition, s);
                h.viewPosition = (uGlobal.uView * vec4<f32>(h.modelPosition, 1.0)).xyz;
                h.depth = calcDepth(h.viewPosition);
                h.cameraNormal = -clipNormal(h.modelPosition / uGlobal.uModelScale, clipFlag);
                h.isCap = true;
            }
        #endif
        h.hit = h.depth < 1.0;
        return h;
    }
#else
    fn solidInteriorCap(hit: CylinderHit, rayOrigin: vec3<f32>, rayDir: vec3<f32>, t: f32, front: CylinderFront, radius: f32, clipFlag: i32) -> CylinderHit {
        return hit;
    }

    fn solidInteriorBackCap(hit: CylinderHit, entryPosition: vec3<f32>, clipFlag: i32) -> CylinderHit {
        return hit;
    }
#endif

// adapted from https://www.shadertoy.com/view/4lcSRn
// The MIT License, Copyright 2016 Inigo Quilez
fn cylinderImpostor(rayOrigin: vec3<f32>, rayDir: vec3<f32>, start: vec3<f32>, end: vec3<f32>, radius: f32, cap: f32, clipFlag: i32) -> CylinderHit {
    var r: CylinderHit;
    r.hit = false;

    let ba = end - start;
    let oc = rayOrigin - start;

    let baba = dot(ba, ba);
    let bard = dot(ba, rayDir);
    let baoc = dot(ba, oc);

    // baba - bard * bard by the cross product, which a float has digits of near the axis; not 0 for a ray along it (seen
    // end on): its hits of the body far away, so it is the caps' within the radius
    let sideways = cross(ba, rayDir);
    let k2 = max(dot(sideways, sideways), 0.000000001 * baba);
    let k1 = baba * dot(oc, rayDir) - baoc * bard;
    let k0 = baba * dot(oc, oc) - baoc * baoc - radius * radius * baba;

    var h = k1 * k1 - k2 * k0;
    if (h < 0.0) {
        return r;
    }

    var topCap = (cap > 0.9 && cap < 1.1) || cap >= 2.9;
    var bottomCap = (cap > 1.9 && cap < 2.1) || cap >= 2.9;

    #if defined(dSolidInterior)
        let topInterior = !topCap;
        let bottomInterior = !bottomCap;
        topCap = true;
        bottomCap = true;
        let solidInterior = true;
    #else
        let topInterior = false;
        let bottomInterior = false;
        let solidInterior = false;
    #endif

    var clipped = false;
    // no front yet: at the far plane (depth is reversed)
    var front = CylinderFront(0.0, 0.0, rayOrigin, false);

    #if defined(dRenderVariant_depth)
        // the back-depth pass wants the farthest intersection
        let depthBack = uGlobal.uDepthBack != 0u;
    #else
        let depthBack = false;
    #endif

    // body outside
    h = sqrt(h);
    var t = (-k1 - h) / k2;
    var y = baoc + t * bard;
    // entry into the closed cylinder: the body entry clamped to the end-cap slab (for back caps of solid interiors)
    let entryT = select(t, max(t, min(-baoc / bard, (baba - baoc) / bard)), abs(bard) > 0.0);
    let entryPosition = rayOrigin + entryT * rayDir;
    if (!depthBack && y > 0.0 && y < baba) {
        r = cylinderHitAt(rayOrigin, rayDir, t, (oc + t * rayDir - ba * y / baba) / radius, false);
        front = CylinderFront(t, r.depth, r.modelPosition, isFrontClipped(r.modelPosition, clipFlag));
        if (front.clipped) {
            r.depth = 2.0;
            r.hit = false;
        }
        if (r.hit) {
            return r;
        }
        clipped = true;
    }

    if (!clipped && !depthBack) {
        var capT = 0.0;
        var capNormal = vec3<f32>(0.0);
        var capInterior = false;
        var hasCap = false;
        if (topCap && y < 0.0) {
            // top cap
            capT = -baoc / bard;
            capNormal = -ba / baba;
            capInterior = topInterior;
            hasCap = abs(k1 + k2 * capT) < h;
        } else if (bottomCap && y >= 0.0) {
            // bottom cap
            capT = (baba - baoc) / bard;
            capNormal = ba / baba;
            capInterior = bottomInterior;
            hasCap = abs(k1 + k2 * capT) < h;
        }
        if (hasCap) {
            r = cylinderHitAt(rayOrigin, rayDir, capT, capNormal, capInterior);
            front = CylinderFront(capT, r.depth, r.modelPosition, isFrontClipped(r.modelPosition, clipFlag));
            if (front.clipped) {
                r.depth = 2.0;
                r.hit = false;
            }
            if (r.hit) {
                #if defined(dSolidInterior)
                    if (r.interior) {
                        r.cameraNormal = -rayDir;
                    }
                #endif
                #if !defined(dClipCylinder)
                    // open ends of solid interiors are seen through (without clipping)
                    r.hit = !r.interior;
                #endif
                return r;
            }
        }
    }

    if (uMaterial.uDoubleSided != 0u || solidInterior || depthBack) {
        // body inside
        h = -h;
        t = (-k1 - h) / k2;
        y = baoc + t * bard;
        var inside = false;
        if (y > 0.0 && y < baba) {
            r = cylinderHitAt(rayOrigin, rayDir, t, -(oc + t * rayDir - ba * y / baba) / radius, true);
            inside = r.hit;
        }

        if (!inside) {
            if (topCap && y < 0.0) {
                // top cap
                t = -baoc / bard;
                if (abs(k1 + k2 * t) < -h) {
                    r = cylinderHitAt(rayOrigin, rayDir, t, ba / baba, true);
                    inside = r.hit;
                }
            } else if (bottomCap && y >= 0.0) {
                // bottom cap
                t = (baba - baoc) / bard;
                if (abs(k1 + k2 * t) < -h) {
                    r = cylinderHitAt(rayOrigin, rayDir, t, -ba / baba, true);
                    inside = r.hit;
                }
            }
        }

        // one call site of each: the compilers inline them with their clip loops, per site
        if (inside) {
            if (depthBack) {
                return solidInteriorBackCap(r, entryPosition, clipFlag);
            }
            return solidInteriorCap(r, rayOrigin, rayDir, t, front, radius, clipFlag);
        }
    }

    r.hit = false;
    return r;
}

@fragment
#if defined(dEndColor) || defined(dAxisColor)
fn fragmentMain(input: VertexOutput) -> FragmentOutput {
    var in = input;
#else
fn fragmentMain(in: VertexOutput) -> FragmentOutput {
#endif
    var out: FragmentOutput;
    ${clip_flag_wgsl('in.vMarkerClipping.y')}
    #if defined(dClipCylinder)
        clipSome = in.vClipSome != 0u;
    #endif

    let rayDir = mix(normalize(in.vModelPosition - uGlobal.uCameraPosition), uGlobal.uCameraDir, uGlobal.uIsOrtho);
    // by the start, for the precision of a long cylinder seen nearly end on: the quad is before all of it
    let rayOrigin = in.vModelPosition + dot(in.vCylinderStart.xyz - in.vModelPosition, rayDir) * rayDir;

    let h = cylinderImpostor(rayOrigin, rayDir, in.vCylinderStart.xyz, in.vCylinderEnd.xyz, in.vCylinderStart.w, in.vCylinderEnd.w, clipFlag);
    if (!h.hit || h.depth < 0.0 || h.depth > 1.0) {
        discard;
    }
    #if defined(dRenderVariant_emissive)
        out.fragDepth = emissiveDepth(h.depth, h.interior);
    #else
        out.fragDepth = h.depth;
    #endif

    let modelPosition = h.modelPosition;
    let viewPosition = h.viewPosition;
    let fragmentDepth = h.depth;
    let interior = h.interior;

    ${fade_lod_wgsl('in.position', 'modelPosition')}
    if (lodFaded) {
        discard;
    }
    if (!h.isCap && clipSome) {
        ${clip_pixel_wgsl('modelPosition')}
    }

    var normal = normalize(adjoint(uGlobal.uView) * -normalize(h.cameraNormal));
    ${round_normal_change_wgsl('in.vCylinderStart.w', 'h.isCap')}

    #if defined(dEndColor)
        let axis = in.vCylinderEnd.xyz - in.vCylinderStart.xyz;
        if (dot(modelPosition - in.vCylinderStart.xyz, axis) > 0.5 * dot(axis, axis)) {
            in.vColor = vec4<f32>(in.vEndColor, in.vColor.w);
        }
    #elif defined(dAxisColor)
        let axis = in.vCylinderEnd.xyz - in.vCylinderStart.xyz;
        let onAxis = clamp(dot(modelPosition - in.vCylinderStart.xyz, axis) / dot(axis, axis), 0.0, 1.0);
        in.vColor = vec4<f32>(mix(in.vColor.rgb, in.vEndColor, onAxis), in.vColor.w);
    #endif
    ${assign_material_wgsl}
    ${apply_occlusion_wgsl}
    ${check_transparency_wgsl}

    #if defined(dRenderVariant_pick)
        ${pick_output_wgsl}
    #elif defined(dRenderVariant_marking)
        ${marking_output_wgsl}
    #elif defined(dRenderVariant_emissive)
        ${emissive_output_wgsl}
    #elif defined(dRenderVariant_depth)
        ${depth_output_wgsl()}
    #else
        ${apply_interior_wgsl}
        ${apply_light_wgsl}
        ${apply_marker_wgsl}
        #if defined(dRenderVariant_tracing)
            ${tracing_output_wgsl('normal', 'ambientPart')}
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
