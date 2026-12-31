/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { animation_wgsl } from './chunks/animation.wgsl.js';
import { clip_flag_wgsl, clip_functions_wgsl, clip_instance_wgsl, clip_pixel_wgsl } from './chunks/clip.wgsl.js';
import { segment_wgsl } from './chunks/segment.wgsl.js';
import {
  solid_interior_cap_normal_wgsl,
  solid_interior_cap_pick_wgsl,
  solid_interior_cap_wgsl,
} from './chunks/solid-interior.wgsl.js';
import { common_wgsl } from './chunks/common.wgsl.js';
import { light_wgsl } from './chunks/light.wgsl.js';
import { flat_normal_change_wgsl, mesh_normal_change_wgsl } from './chunks/environment-light.wgsl.js';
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
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { assign_level_color_wgsl } from './chunks/site-color.wgsl.js';
import { read_from_texture_wgsl } from './chunks/read-from-texture.wgsl.js';
import {
  assign_varyings_wgsl,
  cull_level_instance_wgsl,
  level_band_fragment_wgsl,
  vertex_output_wgsl,
} from './chunks/varyings.wgsl.js';
import {
  TubeAxisAfter,
  TubeAxisBefore,
  TubeEndAfter,
  TubeHidden,
  TubeLinear,
  TubeRadial,
  TubeRing,
  TubeSideEnds,
  TubeRoundCaps,
  TubeShortShift,
  TubeShortSpan,
  TubeStraightEnd,
  TubeStraightStart,
  TubeStraightStep,
  TubeFarShift,
  TubeFarStride,
  TubeGridIds,
  TubeItemIds,
  TubeOctahedronId,
  TubeTightTurn,
} from '../../quad-indices.js';

/** The end of a fragment stage; \`picked\`: after the pick's output */
const fragmentTail = (picked = '') => /* wgsl */ `
    ${assign_material_wgsl}
    ${apply_occlusion_wgsl}
    ${check_transparency_wgsl}

    #if defined(dRenderVariant_pick)
        ${pick_output_wgsl}
        ${picked}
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

/**
 * Tubes: a span of a tube a control point (\`TubesSchema.tTube\`), its surface a grid of vertex ids the vertex stage
 * makes (a spline through the points, a profile swept along it), drawn by a grid's shared indices; shaded as a
 * mesh's surface, its outward faces its front faces
 */
export const tubes_wgsl = /* wgsl */ `
${common_wgsl}
${read_from_texture_wgsl}
${animation_wgsl}
${light_wgsl}
${material_functions_wgsl}
${segment_wgsl}
${clip_functions_wgsl}
${packing_wgsl}

${vertex_output_wgsl(`    // by a triangle's first vertex: whether its profile has flat sides, whether it is a cap's (its middle)
    @location(9) @interpolate(flat) vTubeFace: vec2<f32>,
    // the surface's normal, in view space; and 1 at the vertices of a flat strip (two around): a triangle's all of a strip
    @location(10) vTubeNormal: vec4<f32>,
    // which of two levels of detail a fragment is of (\`cull_level_instance_wgsl\`)
    @location(11) @interpolate(flat) vLevelFade: f32,
    #if defined(dLevelBand) && defined(dCulledPaged)
        @location(12) vLevelBandT: f32,
    #elif defined(dLevelBand)
        // the instance's range of the level (its member's own) and its factor on the distance
        @location(12) @interpolate(flat) vLevelBand: vec3<f32>,
    #endif
    ${lod_instance_output_wgsl(13)}
`)}

${fragment_output_wgsl('    @builtin(frag_depth) fragDepth: f32,')}

/** A vertex of a tube's profile: where it is off the curve (along the frame's normal and binormal) and its normal */
struct TubeSection {
    offset: vec2<f32>,
    normal: vec2<f32>,
    /** 1 for a profile of flat sides, 2 for the corners' (shaded by its faces) */
    flatness: f32,
};

/**
 * Vertex \`around\` (of ${TubeRadial}, or a corner after them: \`TubeCorners\`) of \`profile\` (\`TubeProfile\`) of half
 * the width \`w\` and half the height \`h\`, \`sideEnd\`: a rectangle's corner as the side before ends
 * (\`TubeSideEnds\`)
 */
fn tubeSection(profile: i32, around: i32, sideEnd: bool, w: f32, h: f32) -> TubeSection {
    var section: TubeSection;
    section.flatness = 0.0;
    if (around >= ${TubeRadial}) {
        // a corner of the rectangle of the whole width and height, whatever the profile: four around are a plank
        let angle = ${(Math.PI / 4).toFixed(8)} + ${(Math.PI / 2).toFixed(8)} * f32(around - ${TubeRadial});
        let corner = sign(vec2<f32>(cos(angle), sin(angle)));
        section.offset = corner * vec2<f32>(w, h);
        section.normal = corner * ${Math.SQRT1_2.toFixed(8)};
        // its sides by their faces alone: a corner is one vertex of two sides
        section.flatness = 2.0;
    } else if (profile == 2) {
        // a rectangle: by the quarter, half its vertices from a side's middle to its corner, half from the corner
        // again, with the next side's normal, towards that side's middle
        let quarter = around / ${TubeRadial / 4};
        let m = around % ${TubeRadial / 4};
        let angle = ${(Math.PI / 2).toFixed(8)} * f32(quarter);
        let n = vec2<f32>(round(cos(angle)), round(sin(angle)));
        let along = vec2<f32>(-n.y, n.x);
        let extent = vec2<f32>(w, h);
        let en = abs(dot(n, extent));
        let ea = abs(dot(along, extent));
        let own = m < ${TubeRadial / 8};
        let toCorner = select(1.0, f32(m) / ${TubeRadial / 8 - 1}.0, own);
        let toSide = select(1.0 - f32(m - ${TubeRadial / 8}) / ${TubeRadial / 8}.0, 1.0, own);
        section.offset = n * en * toSide + along * ea * toCorner;
        section.normal = select(along, n, own || sideEnd);
        section.flatness = 1.0;
    } else if (profile == 1 && w > h) {
        // a circle cut in two halves, apart: no vertex on the cut
        let angle = ${((2 * Math.PI) / TubeRadial).toFixed(8)} * (f32(around) + 0.5);
        let c = cos(angle);
        let sn = sin(angle);
        section.offset = vec2<f32>(h * c + sign(c) * (w - h), h * sn);
        section.normal = vec2<f32>(c, sn);
    } else {
        let angle = ${((2 * Math.PI) / TubeRadial).toFixed(8)} * f32(around);
        let c = cos(angle);
        let sn = sin(angle);
        section.offset = vec2<f32>(w * c, h * sn);
        section.normal = normalize(vec2<f32>(max(h, 1e-6) * c, max(w, 1e-6) * sn));
    }
    return section;
}

fn tubeOverhang(flags: vec4<f32>) -> f32 {
    // how far a chain goes past a point at its end, by the point's half height and arrow: twice its size
    return select(2.0 * flags.x, -flags.z, flags.z < 0.0);
}

fn tubeUnit(v: vec3<f32>) -> vec3<f32> {
    return select(vec3<f32>(0.0, 0.0, 1.0), normalize(v), dot(v, v) > 1e-12);
}

/** The curve's direction about where a frame's direction \`across\` is of, by the chord there: at right angles to it */
fn tubeAlong(chord: vec3<f32>, across: vec3<f32>) -> vec3<f32> {
    return tubeUnit(chord - across * dot(chord, across));
}

/** \`v\`, across \`along\`, turned as \`along\` is by the least turn to \`to\` (both unit): across \`to\` */
fn tubeTransport(v: vec3<f32>, along: vec3<f32>, to: vec3<f32>) -> vec3<f32> {
    return v - (along + to) * (dot(v, to) / max(1.0 + dot(along, to), 1e-3));
}

/**
 * Control point \`i\`, wiggled as a mesh's vertex of its group is (\`applyWiggle\`, by the point's own layer value):
 * the points, not the surface's vertices, so the ring two spans share stays one whatever their groups
 */
fn tubePoint(in: VertexInput, i: i32) -> vec3<f32> {
    let point = read_tTube(i * 3).xyz;
    let group = readGroup_tTube(i * 3);
    #if defined(dWiggle)
        #if defined(dSegmented)
            let wiggleSegment = segmentGroups(in);
            let wiggleGroupInstance = wiggleSegment.y + i32(in.aInstance) * wiggleSegment.x + i32(group);
        #else
            let wiggleGroupInstance = i32(in.aInstance) * i32(uObject.uGroupCount) + i32(group);
        #endif
        let wiggleIndex = select(wiggleGroupInstance, i32(in.aInstance), uObject.uInstanceGranularity != 0u);
        let wiggle = read_tWiggle(wiggleIndex).r * uMaterial.uWiggleStrength;
    #else
        let wiggle = 0.0;
    #endif
    return applyWiggle(point, f32(group), wiggle);
}

/**
 * From point \`i\`, where the trace goes on straight (\`TubeStraightStart\`, \`TubeStraightEnd\`), to its point beyond, after
 * it (\`atEnd\`) or before it: a trace of one point holds the one before it
 */
fn tubeBeyond(i: i32, atEnd: bool) -> vec3<f32> {
    let held = read_tTube(i * 3 + 1).xyz;
    let isStart = (i32(read_tTube(i * 3 + 2).y) & ${TubeStraightStart}) != 0;
    return select(held, -held, atEnd && isStart);
}

/** The end of the axis at such a point \`i\`: what the trace next to it goes on to */
fn tubeAxisEnd(in: VertexInput, i: i32, atEnd: bool) -> vec3<f32> {
    let beyond = tubeBeyond(i, atEnd);
    return tubePoint(in, i) + beyond - ${TubeStraightStep.toFixed(1)} * tubeUnit(beyond);
}

/**
 * The direction across at such a point \`i\`, which holds none: its neighbor's in its trace (one for all its span, it is
 * round), of a trace of two points or fewer any
 */
fn tubeEndAcross(i: i32, isStart: bool, isEnd: bool) -> vec3<f32> {
    let j = select(i - 1, i + 1, isStart);
    if ((isStart && isEnd) || (i32(read_tTube(j * 3 + 2).y) & ${TubeStraightStart | TubeStraightEnd}) != 0) {
        return vec3<f32>(1.0, 0.0, 0.0);
    }
    return read_tTube(j * 3 + 1).xyz;
}

@vertex
fn vertexMain(in: VertexInput) -> VertexOutput {
    var out: VertexOutput;

    // the control point (3 texels of \`tTube\`) and the vertex of its span's grid (rings of vertices around)
    var item = i32(in.vertexIndex) / ${TubeItemIds};
    let gridId = i32(in.vertexIndex) % ${TubeItemIds};
    #if defined(dSegmented) && defined(dItemClasses)
        // a class's draw (\`uIsoClass\`): its points from 0 for every copy, a copy's from its member's first; those past
        // its member's points not drawn
        if (uDraw.uIsoClass != 0) {
            let classItems = segmentClassItems(in);
            if (item >= classItems.x) {
                out.position = vec4<f32>(0.0, 0.0, 2.0, 1.0);
                return out;
            }
            item += classItems.y;
        }
    #endif
    // the data vertex ('vertex' color and layers): the point
    let vertexId = item;
    let pointFrame = read_tTube(item * 3 + 1); // the direction across the tube, half the width
    let pointFlags = read_tTube(item * 3 + 2); // half the height, chain, caps and profile, arrow, tension
    // an integer (\`rgb32f-i32\`)
    let group = readGroup_tTube(item * 3);
    ${assign_varyings_wgsl}

    let aTransform = affineTransform(in.aTransform0, in.aTransform1, in.aTransform2);
    let transform = applyTumble(aTransform, invariantBoundingSphere(in));
    // the span from halfway to the point before to halfway to the next, a spline through the points (of their
    // tensions): a ring two spans share is the same from either (the same points, the same parameter), at a chain's
    // end the half beyond it folded onto the ring at the point
    // a ring before and one after are the caps': a cap's middle, or the span's end ring again where it has no cap
    let code = i32(pointFlags.y);
    var tubePosition = vec3<f32>(0.0);
    var tubeDir = vec3<f32>(0.0, 0.0, 1.0);
    var tubeFlat = 0.0;
    var tubeCap = 0.0;
    var tubeStrip = 0.0;
    var tubeDrop = false;
    let tubeOctahedron = gridId >= ${TubeOctahedronId};
    if (tubeOctahedron) {
        // the whole tube's octahedron, the first point's (\`tube-octahedron.ts\`): an end of one of its half axes
        let axis = (gridId - ${TubeOctahedronId}) / 2;
        let first = pointFrame.xyz;
        let frameU = normalize(cross(first, select(vec3<f32>(1.0, 0.0, 0.0), vec3<f32>(0.0, 1.0, 0.0), abs(first.x) > 0.9)));
        let frameV = cross(first, frameU);
        let second = cos(pointFlags.w) * frameU + sin(pointFlags.w) * frameV;
        let axisDir = select(select(cross(first, second), second, axis == 1), first, axis == 0);
        let axisLength = select(select(pointFlags.z, pointFlags.x, axis == 1), pointFrame.w, axis == 0);
        // out along the axes, as a sphere's
        tubeDir = select(axisDir, -axisDir, (gridId & 1) == 1);
        // a pixel's area at least (its mean over all directions), as a strip is a pixel wide: smaller, most copies
        // would fall between the pixels' centers
        let octahedronCenter = tubePoint(in, item);
        let octahedronView = uGlobal.uView * uGlobal.uModel * uObject.uObjectTransform * transform;
        let octahedronScale = sqrt(max(dot(octahedronView[0].xyz, octahedronView[0].xyz), 1e-12));
        let octahedronPixel = cssPixelSize(
            -(octahedronView * vec4<f32>(octahedronCenter, 1.0)).z,
            uGlobal.uIsOrtho == 1.0,
            uGlobal.uProjection[1][1],
            uGlobal.uDrawnCssHeight,
        ) / octahedronScale;
        let octahedronFaces = vec3<f32>(
            pointFrame.w * pointFlags.x,
            pointFlags.x * pointFlags.z,
            pointFlags.z * pointFrame.w,
        );
        let octahedronSide = sqrt(max(length(octahedronFaces), 1e-12));
        tubePosition = octahedronCenter + tubeDir * (axisLength * max(1.0, octahedronPixel / octahedronSide));
    } else if (gridId >= ${TubeGridIds}) {
        // the far level: a strip across the view from every ${TubeFarStride}-th point of a chain to the one as many on (or the
        // chain's last, \`farAhead\` points on), as wide as the profiles there, a pixel at least; its face's normal
        let farAhead = (code >> ${TubeFarShift + 2}) & 7;
        let farTo = item + farAhead;
        tubeDrop = ((code >> ${TubeFarShift}) & 3) != 0 || farAhead == 0;
        let farEnd = gridId >= ${TubeGridIds + 2};
        let farView = uGlobal.uView * uGlobal.uModel * uObject.uObjectTransform * transform;
        let farBasis = mat3x3<f32>(farView[0].xyz, farView[1].xyz, farView[2].xyz);
        let farFrom = tubePoint(in, item);
        let farOn = tubePoint(in, farTo);
        let viewFrom = (farView * vec4<f32>(farFrom, 1.0)).xyz;
        let viewOn = (farView * vec4<f32>(farOn, 1.0)).xyz;
        let viewAt = select(viewFrom, viewOn, farEnd);
        let ortho = uGlobal.uIsOrtho == 1.0;
        // towards the eye, from the strip's middle: one direction across for both ends
        let toEye = select(-0.5 * (viewFrom + viewOn), vec3<f32>(0.0, 0.0, 1.0), ortho);
        let farAcross = tubeUnit(cross(viewOn - viewFrom, toEye));
        let farScale = max(dot(farView[0].xyz, farView[0].xyz), 1e-12);
        let farFrame = select(pointFrame.w, read_tTube(farTo * 3 + 1).w, farEnd);
        let farHeight = select(pointFlags.x, read_tTube(farTo * 3 + 2).x, farEnd);
        let farPixel = cssPixelSize(-viewAt.z, ortho, uGlobal.uProjection[1][1], uGlobal.uDrawnCssHeight);
        let farHalf = max(0.5 * (farFrame + farHeight) * sqrt(farScale), 0.5 * farPixel);
        let farSide = select(-1.0, 1.0, (gridId & 1) == 1);
        // back to the points' space (the transforms a rotation and a uniform scale)
        tubePosition = select(farFrom, farOn, farEnd) + (farAcross * (farSide * farHalf)) * farBasis / farScale;
        tubeDir = tubeUnit(toEye * farBasis);
        tubeFlat = 2.0;
        tubeStrip = 1.0;
    } else {
        let gridRing = gridId / ${TubeRing};
        let ring = clamp(gridRing - 1, 0, ${TubeLinear});
        let aroundId = gridId % ${TubeRing};
        let sideEnd = aroundId >= ${TubeSideEnds};
        let around = select(aroundId, (aroundId - ${TubeSideEnds}) * ${TubeRadial / 4} + ${TubeRadial / 8}, sideEnd);
        // on finer grids no triangle has these at all its corners
        tubeStrip = select(0.0, 1.0, around == 0 || around == ${TubeRadial / 2});
        let before = code & 3;
        let after = (code >> 2) & 3;
        let startCap = (code & 16) != 0;
        let endCap = (code & 32) != 0;
        var spanT = f32(ring) / ${TubeLinear}.0;
        // a round cap: the span closes to a pole at its end, as half an ellipsoid as long as the span (of caps at both
        // ends each half of it), its rings by even angles from where it starts (\`domeAngle\` 0) to the pole
        let domed = (code & ${TubeRoundCaps}) != 0 && around < ${TubeRadial} && (startCap || endCap);
        var domeAngle = 0.0;
        // towards the end the cap is at
        var domeSide = 0.0;
        if (domed) {
            // a chain's end has no half beyond its point
            let spanFrom = select(0.0, 0.5, before == 0);
            let spanTo = select(1.0, 0.5, after == 0);
            let both = startCap && endCap;
            let atStart = startCap && (!endCap || spanT < 0.5);
            let domeFrom = select(select(spanFrom, spanTo, startCap), 0.5 * (spanFrom + spanTo), both);
            let domeTo = select(spanTo, spanFrom, atStart);
            let u = select(select(spanT, 1.0 - spanT, startCap), abs(2.0 * spanT - 1.0), both);
            domeAngle = u * ${(Math.PI / 2).toFixed(8)};
            domeSide = select(1.0, -1.0, atStart);
            spanT = domeFrom + (domeTo - domeFrom) * sin(domeAngle);
        }
        // the trace continued straight beyond the point (a helix along its axis: its ends)
        let straightStart = (code & ${TubeStraightStart}) != 0;
        let straightEnd = (code & ${TubeStraightEnd}) != 0;
        var t = spanT;
        if (before == 0) {
            t = max(t, 0.5);
        }
        if (after == 0) {
            t = min(t, 0.5);
        }
        let firstHalf = t < 0.5;
        // the half beyond the point where the trace is continued: not the chain's next points'
        let beyondStart = firstHalf && straightStart;
        let beyondEnd = !firstHalf && straightEnd;
        // the segment of the parameter: from the point before to this one, or from this one to the next
        let ia = select(item, item - 1, firstHalf && !beyondStart);
        // from where the span starts in the segment before to as far into the next: halfway, a short span's nearer
        let shift = select(0.5, ${TubeShortShift}, (code & ${TubeShortSpan}) != 0);
        let s = select((t - 0.5) * 2.0 * shift, shift + 2.0 * t * (1.0 - shift), firstHalf);
        let hasB = (firstHalf || after >= 1) && !beyondStart && !beyondEnd;
        let hasP = select(before >= 1, before >= 2, firstHalf);
        let hasN = hasB && select(after >= 2, after >= 1, firstHalf);
        let ib = select(ia, ia + 1, hasB);
        var p0 = tubePoint(in, select(ia, ia - 1, hasP));
        var p1 = tubePoint(in, ia);
        var p2 = tubePoint(in, ib);
        var p3 = tubePoint(in, select(ib, ib + 1, hasN));
        let flagsA = read_tTube(ia * 3 + 2);
        let flagsB = read_tTube(ib * 3 + 2);
        if (beyondStart) {
            let beyond = tubeBeyond(item, false);
            p3 = p1 - beyond;
            if (!straightEnd) {
                p3 = tubePoint(in, item + 1);
            }
            p2 = p1;
            p1 = p2 + beyond;
            p0 = p1 + ${TubeStraightStep.toFixed(1)} * tubeUnit(beyond);
        } else if (beyondEnd) {
            let beyond = tubeBeyond(item, true);
            p0 = p1 - beyond;
            if (!straightStart) {
                p0 = tubePoint(in, item - 1);
            }
            p2 = p1 + beyond;
            p3 = p2 + ${TubeStraightStep.toFixed(1)} * tubeUnit(beyond);
        } else {
            let codeA = i32(flagsA.y);
            let codeB = i32(flagsB.y);
            // a segment next to where the trace is continued: its point beyond
            if ((codeA & ${TubeStraightStart}) != 0) {
                p0 = p1 + tubeBeyond(ia, false);
            }
            if ((codeB & ${TubeStraightEnd}) != 0) {
                p3 = p2 + tubeBeyond(ib, true);
            }
            // next to a helix along its axis: as far beyond the axis' end as from here to it, the span's end on it
            if ((codeA & ${TubeAxisAfter}) != 0) {
                p2 = 2.0 * tubeAxisEnd(in, ib, false) - p1;
                p3 = 2.0 * p2 - p1;
            }
            // (a chain's last point: no segment, both its points the same)
            if (hasB && (codeB & ${TubeAxisBefore}) != 0) {
                p1 = 2.0 * tubeAxisEnd(in, ia, true) - p2;
                p0 = 2.0 * p1 - p2;
            }
            // the segment before or after that one
            if ((codeA & ${TubeAxisBefore}) != 0) {
                p0 = 2.0 * tubeAxisEnd(in, ia - 1, true) - p1;
            }
            if ((codeB & ${TubeAxisAfter}) != 0) {
                p3 = 2.0 * tubeAxisEnd(in, ib + 1, false) - p2;
            }
        }
        // the points' sizes and profiles mixed along the segment. Up to a cap the span's own profile: there the
        // neighbor is another kind, and the ring is not shared; its size on to the neighbor's (by how far either goes
        // past its point, twice its size), an arrow's width its own
        let own = select(endCap, startCap, firstHalf);
        var flagsTo = select(flagsB, flagsA, firstHalf);
        if (beyondStart && before >= 1) {
            flagsTo = read_tTube((item - 1) * 3 + 2);
        } else if (beyondEnd && after >= 1) {
            flagsTo = read_tTube((item + 1) * 3 + 2);
        }
        let sizeTo = select(1.0, tubeOverhang(flagsTo) / max(tubeOverhang(pointFlags), 1e-6), own);
        let widthTo = select(sizeTo, 1.0, pointFlags.z > 0.0);
        let scaleA = select(vec2<f32>(1.0), vec2<f32>(widthTo, sizeTo), firstHalf);
        let scaleB = select(vec2<f32>(widthTo, sizeTo), vec2<f32>(1.0), firstHalf);
        // the span's own tension, towards a cap the standard one (a helix eased into what it meets): the same from
        // either span at the ring two share
        let capTension = select(pointFlags.w, 0.5, select(endCap, startCap, firstHalf));
        let tension = mix(capTension, pointFlags.w, select(1.0 - spanT, spanT, firstHalf));
        let sizeA = select(read_tTube(ia * 3 + 1).w, pointFrame.w, own);
        let sizeB = select(read_tTube(ib * 3 + 1).w, pointFrame.w, own);
        let shapeA = select(flagsA, pointFlags, own);
        let shapeB = select(flagsB, pointFlags, own);
        let v0 = (p2 - p0) * tension;
        let v1 = (p3 - p1) * tension;
        let c3 = 2.0 * (p1 - p2) + v0 + v1;
        let c2 = 3.0 * (p2 - p1) - 2.0 * v0 - v1;
        var curve = p1 + s * (v0 + s * (c2 + s * c3));
        var tangent = v0 + s * (2.0 * c2 + s * 3.0 * c3);
        // how far the curve goes over the span
        let spanLength = length(tangent);
        tangent = select(vec3<f32>(0.0, 0.0, 1.0), normalize(tangent), dot(tangent, tangent) > 1e-12);
        // the direction across: the span's own halfway from the point before, the next span's halfway to the next point
        // (one for the whole span where the next point holds none)
        let hasNext = after >= 1 && !straightEnd && (code & ${TubeAxisAfter | TubeEndAfter}) == 0;
        var dirHere = pointFrame.xyz;
        if (straightStart || straightEnd) {
            dirHere = tubeEndAcross(item, straightStart, straightEnd);
        }
        let dirNext = select(dirHere, read_tTube(select(item, item + 1, hasNext) * 3 + 1).xyz, hasNext);
        // turned by the angle between them, evenly
        let dirDot = clamp(dot(dirHere, dirNext), -1.0, 1.0);
        var across = mix(dirHere, dirNext, t);
        let chordIn = select(p1 - p0, p2 - p1, firstHalf);
        let chordOut = select(p2 - p1, p3 - p2, firstHalf);
        let midAcross = tubeUnit(dirHere + dirNext);
        let midAlong = dot(midAcross, tubeUnit(tubeUnit(chordIn) + tubeUnit(chordOut)));
        if (hasNext && dot(chordIn, chordIn) > 1e-12 && midAlong * midAlong > ${TubeTightTurn}) {
            // a tight turn whose directions across pass by the curve's own between them, what is left across it
            // snapping around: both turned along with the curve to here, then one into the other, evenly around it
            let alongHere = tubeAlong(chordIn, dirHere);
            let alongNext = tubeAlong(chordOut, dirNext);
            // a profile is the same turned half around: towards the nearer of the two, one for the whole span
            let nextSide = select(1.0, -1.0, dot(tubeTransport(dirHere, alongHere, alongNext), dirNext) < 0.0);
            let acrossHere = tubeTransport(dirHere, alongHere, tangent);
            let acrossNext = nextSide * tubeTransport(dirNext, alongNext, tangent);
            let acrossSide = cross(tangent, acrossHere);
            let angle = t * atan2(dot(acrossSide, acrossNext), dot(acrossHere, acrossNext));
            across = acrossHere * cos(angle) + acrossSide * sin(angle);
        } else {
            let dirOff = dirNext - dirHere * dirDot;
            if (dirDot < 0.9995 && dot(dirOff, dirOff) > 1e-12) {
                let angle = acos(dirDot) * t;
                across = dirHere * cos(angle) + normalize(dirOff) * sin(angle);
            }
        }
        across -= tangent * dot(across, tangent);
        if (dot(across, across) < 1e-12) {
            across = cross(tangent, select(vec3<f32>(1.0, 0.0, 0.0), vec3<f32>(0.0, 1.0, 0.0), abs(tangent.x) > 0.9));
        }
        across = normalize(across);
        let binormal = cross(tangent, across);
        // a profile turned a quarter (4 more): its width along the binormal
        let profileA = (i32(shapeA.y) >> 6) & 7;
        let profileB = (i32(shapeB.y) >> 6) & 7;
        var sectionA = tubeSection(profileA % 4, around, sideEnd, sizeA * scaleA.x, shapeA.x * scaleA.y);
        var sectionB = tubeSection(profileB % 4, around, sideEnd, sizeB * scaleB.x, shapeB.x * scaleB.y);
        // a round profile at a coarser grid as wide as at the finest drawn on average: the level's scale (a draw of
        // levels, \`getTubeWidthScale\`; flat sides and corners as they are)
        let tubeLod = uDraw.uLod;
        if (tubeLod.w != 0.0 && (tubeLod.x != 0.0 || tubeLod.y != 0.0)) {
            #if defined(dSegmented)
                let tubeWidth = abs(segmentLod(in, uDraw.uLodLevel));
            #else
                let tubeWidth = abs(tubeLod.w);
            #endif
            sectionA.offset *= select(1.0, tubeWidth, sectionA.flatness == 0.0);
            sectionB.offset *= select(1.0, tubeWidth, sectionB.flatness == 0.0);
        }
        if (profileA >= 4) {
            sectionA.offset = vec2<f32>(-sectionA.offset.y, sectionA.offset.x);
            sectionA.normal = vec2<f32>(-sectionA.normal.y, sectionA.normal.x);
        }
        if (profileB >= 4) {
            sectionB.offset = vec2<f32>(-sectionB.offset.y, sectionB.offset.x);
            sectionB.normal = vec2<f32>(-sectionB.normal.y, sectionB.normal.x);
        }
        var offset = mix(sectionA.offset, sectionB.offset, s);
        let sectionNormal = normalize(mix(sectionA.normal, sectionB.normal, s));
        // an arrow: its width by the factor at the span's start, to nothing at its end (of a chain's first or last point
        // half a span)
        tubeDir = sectionNormal.x * across + sectionNormal.y * binormal;
        if (pointFlags.z > 0.0) {
            let arrowRate = select(1.0, 2.0, before == 0 || after == 0);
            offset.x *= pointFlags.z * clamp((select(1.0, 0.5, after == 0) - spanT) * arrowRate, 0.0, 1.0);
            // its sides lean forward by the taper: the width lost over the span's length
            let taper = arrowRate * pointFlags.z * pointFrame.w / max(spanLength, 1e-6);
            tubeDir = normalize(tubeDir + tangent * abs(sectionNormal.x) * taper);
        }
        tubeFlat = mix(sectionA.flatness, sectionB.flatness, s);
        // how far a chain goes past its end's point: twice the height, or what the point says
        let overhang = tubeOverhang(pointFlags);
        // a round cap's ring: its share of the profile, and by as much its normal from the pole's towards the profile's
        // (as a built tube's, \`addTube\`: eased in where the cap starts)
        if (domed) {
            let share = cos(domeAngle);
            offset *= share;
            let lean = share * ${(Math.PI / 2).toFixed(8)};
            tubeDir = normalize(tubeDir * sin(lean) + tangent * (domeSide * cos(lean)));
        }
        // a cap: the ring closed to its middle, flat
        if (gridRing == 0 && startCap) {
            offset = vec2<f32>(0.0);
            tubeDir = -tangent;
            // a round cap's pole: its fan of no area
            tubeCap = select(1.0, 0.0, domed);
        } else if (gridRing == ${TubeLinear + 2} && endCap) {
            offset = vec2<f32>(0.0);
            tubeDir = tangent;
            tubeCap = select(1.0, 0.0, domed);
        }
        // a chain's end: its last ring out by that, along the curve there; a round cap's rings by their share of it
        if (domed) {
            if (select(after == 0, before == 0, domeSide < 0.0)) {
                curve += tangent * (domeSide * overhang * sin(domeAngle));
            }
        } else if (before == 0 && spanT <= 0.5) {
            curve -= tangent * overhang;
        } else if (after == 0 && spanT >= 0.5) {
            curve += tangent * overhang;
        }
        tubePosition = curve + offset.x * across + offset.y * binormal;
        // a chain of one point: a sphere, as far around it as a chain goes past its end, the rings its circles from pole
        // to pole
        if (before == 0 && after == 0) {
            let polar = ${Math.PI.toFixed(8)} * f32(ring) / ${TubeLinear}.0;
            // a corner's: from the eighth turn, by the quarter
            let azimuth = select(
                ${((2 * Math.PI) / TubeRadial).toFixed(8)} * f32(around),
                ${(Math.PI / 4).toFixed(8)} + ${(Math.PI / 2).toFixed(8)} * f32(around - ${TubeRadial}),
                around >= ${TubeRadial},
            );
            tubeDir = -cos(polar) * tangent + sin(polar) * (cos(azimuth) * across + sin(azimuth) * binormal);
            tubePosition = p1 + tubeDir * overhang;
            tubeFlat = 0.0;
            tubeCap = 0.0;
        }
    }

    let world = uObject.uObjectTransform * (transform * vec4<f32>(tubePosition, 1.0));
    var modelPosition = (uGlobal.uModel * world).xyz;
    out.vModelPosition = modelPosition;
    ${assign_level_color_wgsl('segmentSiteColorBase(in)', 'tubeOctahedron', 'transform')}
    let mvPosition = uGlobal.uView * vec4<f32>(modelPosition, 1.0);
    out.vViewPosition = mvPosition.xyz;
    out.position = uGlobal.uProjection * mvPosition;
    #if defined(dSolidInterior)
        if (uDraw.uSolidInteriorPass != 0) {
            // the back faces of the cap passes kept in front of the far plane (clip z is reversed)
            out.position.z = max(out.position.z, out.position.w * 0.0001);
        }
    #endif
    // one level of detail an instance: dropped from the other levels' draws
    ${cull_level_instance_wgsl}
    ${lod_instance_distance_wgsl('transform')}
    // a point held for its neighbors alone (a piece's, of the chain beyond its cut): not drawn
    if (((code & ${TubeHidden}) != 0 && !tubeOctahedron) || tubeDrop) {
        out.position.z = 2.0 * out.position.w;
    }
    let instanceNormal = adjoint(uObject.uObjectTransform) * (adjoint(transform) * tubeDir);
    // the model a uniform scale
    out.vTubeNormal = vec4<f32>(normalize(adjoint(uGlobal.uView) * instanceNormal), tubeStrip);
    out.vTubeFace = vec2<f32>(tubeFlat, tubeCap);
    ${clip_instance_wgsl}
    return out;
}

// the surface the vertex stage made, shaded as a mesh's
@fragment
fn fragmentMain(in: VertexOutput, @builtin(front_facing) frontFacing: bool) -> FragmentOutput {
    var out: FragmentOutput;
    ${clip_flag_wgsl('in.vMarkerClipping.y')}
    // derivatives in uniform control flow
    let fdx = dpdx(in.vViewPosition);
    let fdy = dpdy(in.vViewPosition);
    ${mesh_normal_change_wgsl('in.vTubeNormal.xyz')}
    // a triangle of a flat strip: the same at its corners (a finer grid's has it along an edge at most)
    let stripChange = fwidth(in.vTubeNormal.w);
    let strip = in.vTubeNormal.w > 0.999 && stripChange < 1e-5;
    #if defined(dSolidInterior)
        // as a mesh's; a tube's outward faces are its front faces
        ${solid_interior_cap_wgsl}
    #else
        let capPass = false;
        let fragmentDepth = in.position.z;
        let viewPosition = in.vViewPosition;
        let modelPosition = in.vModelPosition;
    #endif
    // a cap is the interior, but in the depth passes: the visible surface there
    var interior = !frontFacing;
    #if defined(dSolidInterior)
        if (capPass) {
            #if defined(dRenderVariant_depth)
                interior = false;
            #else
                interior = true;
            #endif
        }
    #endif
    out.fragDepth = fragmentDepth;
    ${clip_pixel_wgsl('modelPosition')}
    // after the mark pass returned (it needs every face) and at the cap's position
    var levelFade = in.vLevelFade;
    ${level_band_fragment_wgsl('levelFade', 'modelPosition')}
    ${fade_lod_wgsl('in.position', 'modelPosition')}
    if (lodFaded || fadeLevel(in.position, levelFade)) {
        discard;
    }
    // flipped, the outward faces are the back faces, lit as they are unflipped (a mesh's smooth normals too)
    #if defined(dFlipSided)
        let outward = !frontFacing;
    #else
        let outward = frontFacing;
    #endif
    // a flat strip has no inside: its back is in the place of its front, not drawn (a mesh's flat level); of the last
    // level's one strip, facing the eye, either side is its front
    if (strip && !capPass) {
        if (in.vTubeFace.x < 1.5 && !outward) {
            discard;
        }
        #if defined(dFlipSided)
            interior = true;
        #else
            interior = false;
        #endif
    }
    var normal = -normalize(in.vTubeNormal.xyz) * select(-1.0, 1.0, outward);
    // its face's normal for a flat strip (its two vertices' around are opposite, in its plane or, twisted, mixed to any
    // other), a plank's sides and a cap. Never by how far the vertices' are off it: a flat ellipse's are, at a coarse
    // grid, and the pixels one way and the other drew lines along a helix's edges
    let faceNormal = normalize(cross(fdx, fdy));
    if (strip || in.vTubeFace.y > 0.5 || in.vTubeFace.x > 1.5) {
        normal = faceNormal;
        ${flat_normal_change_wgsl}
    }
    #if defined(dFlatShaded)
        normal = faceNormal;
        #if defined(dFlipSided)
            normal = -normal;
        #endif
    #endif
    #if defined(dSolidInterior)
        ${solid_interior_cap_normal_wgsl}
    #endif
${fragmentTail(`#if defined(dSolidInterior)
            ${solid_interior_cap_pick_wgsl}
        #endif`)}
`;
