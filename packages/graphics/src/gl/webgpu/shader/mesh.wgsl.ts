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
import {
  apply_interior_wgsl,
  apply_light_wgsl,
  apply_fog_wgsl,
  apply_marker_wgsl,
  assign_material_wgsl,
  apply_occlusion_wgsl,
  check_transparency_wgsl,
  material_functions_wgsl,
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
import { iso_local_index_wgsl, iso_vertex_wgsl } from './chunks/iso-vertex.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { read_from_texture_wgsl } from './chunks/read-from-texture.wgsl.js';
import { assign_varyings_wgsl, grid_functions_wgsl, vertex_output_wgsl } from './chunks/varyings.wgsl.js';

export const mesh_wgsl = /* wgsl */ `
${common_wgsl}
${read_from_texture_wgsl}
${animation_wgsl}
${light_wgsl}
${material_functions_wgsl}
${segment_wgsl}
${clip_functions_wgsl}
${packing_wgsl}
${grid_functions_wgsl}

${vertex_output_wgsl('    @location(9) vNormal: vec3<f32>,')}
${fragment_output_wgsl(`#if defined(dSolidInterior)
    @builtin(frag_depth) fragDepth: f32,
#endif`)}

#if defined(dGeometryType_textureMesh) && defined(dIsoArena)
/** the surface's page table's base in \`sIsoTable\`: the object's, or merged its segment's (set first) */
var<private> isoTableBase: u32;
${iso_vertex_wgsl('sIsoTable', 'sIsoVertices', 'isoTableBase')}
${iso_local_index_wgsl('sIsoTable', 'sIsoPageIndex', 'isoTableBase')}
#endif

@vertex
fn vertexMain(in: VertexInput) -> VertexOutput {
    var out: VertexOutput;

    #if defined(dGeometryType_textureMesh) && defined(dIsoArena)
        // drawn indexed by the arena's triangles: the vertex index is the vertex's slot in pages of the vertex arena
        // (a range's triangles past its count, of draws of the CPU's upper bound, degenerate). Merged, each segment's
        // table at its base
        #if defined(dSegmented)
            isoTableBase = segmentIsoTableBase(in);
        #else
            isoTableBase = u32(uObject.uIsoTableBase);
        #endif
        let slot = in.vertexIndex;
        // the data index of the vertex (\`vertex\`, \`vertexInstance\` data): its index in the surface, its data's stride
        // the surface's vertex capacity (\`uIsoVertexCapacity\`)
        let vertexId = i32(isoLocalIndex(slot));
        let group = i32(isoPackedGroup(slot)) - 1;
        let basePosition = isoPosition(slot);
        let baseNormal = isoNormal(slot);
    #elif defined(dGeometryType_textureMesh)
        // unindexed, the vertex data in textures (e.g. computed on the GPU)
        let vertexId = i32(in.vertexIndex);
        // four bytes (as \`packPickId\`: the 24 low bits of group + 1 in rgb, the top byte in alpha)
        let packed = vec4<u32>(readFromTexture(tGroup, vertexId) * 255.0 + 0.5);
        let group = i32(((packed.a << 24u) | (packed.r << 16u) | (packed.g << 8u) | packed.b) - 1u);
        let basePosition = readFromTexture(tPosition, vertexId).xyz;
        let baseNormal = readFromTexture(tNormal, vertexId).xyz;
    #else
        let vertexId = i32(in.vertexIndex);
        let group = i32(in.aGroup);
        let basePosition = in.aPosition;
        let baseNormal = octDecode(in.aNormal);
    #endif

    let aTransform = affineTransform(in.aTransform0, in.aTransform1, in.aTransform2);
    let transform = applyTumble(aTransform, invariantBoundingSphere(in));
    ${assign_wiggle_wgsl}
    var position4 = vec4<f32>(applyWiggle(basePosition, f32(group), wiggle), 1.0);
    #if defined(dGeometryType_mesh)
        if (uObject.uScreenSize > 0.0) {
            // constant on screen: scaled about the instance's origin by the world size of a CSS pixel there, as
            // \`OverlayCamera\` bounds it
            let originDepth = max(-(uGlobal.uModelView * (uObject.uObjectTransform * transform[3])).z, 0.0);
            let pixelDistance = select(2.0 * originDepth, 2.0, uGlobal.uIsOrtho == 1.0);
            let pixelSize = pixelDistance / (uGlobal.uProjection[1][1] * uGlobal.uCssHeight);
            position4 = vec4<f32>(position4.xyz * (uObject.uScreenSize * pixelSize / uGlobal.uModelScale), 1.0);
        }
    #endif
    // the position transformed, not the matrices multiplied first (three 4x4 products a vertex): the instance's
    // transform, the object's transient one, then the model and view
    let placed = transform * position4;
    let world = uObject.uObjectTransform * placed;
    out.vModelPosition = (uGlobal.uModel * world).xyz;
    let mvPosition = uGlobal.uModelView * world;
    out.vViewPosition = mvPosition.xyz;
    out.position = uGlobal.uProjection * mvPosition;
    #if defined(dGeometryType_mesh)
        if (uObject.uDepthOffset > 0.0) {
            // in depth only: its pixels stay; kept in front of the camera and within the depth range (as points'
            // \`uPointDepthOffset\`: closer than the offset, at the near plane)
            var offsetZ = mvPosition.z + uObject.uDepthOffset * uGlobal.uModelScale;
            if (uGlobal.uIsOrtho != 1.0) {
                offsetZ = min(offsetZ, mvPosition.z * 1e-3);
            }
            let offsetPosition = uGlobal.uProjection * vec4<f32>(mvPosition.xy, offsetZ, 1.0);
            out.position.z = clamp(offsetPosition.z / offsetPosition.w, 1e-6, 1.0 - 1e-6) * out.position.w;
        }
    #endif

    // after the positions: grid data (smoothed colors) is read at the vertex position
    let gridPosition = basePosition;
    // where the instance is placed, without the transient transform: grids are built from \`aTransform\` (\`uModel\` is
    // the camera's uniform scale, its scene group's view the identity)
    let gridModelPosition = placed.xyz;
    ${assign_varyings_wgsl}

    // the normal by each transform's cofactors in turn (those of a product are the product of theirs)
    let instanceNormal = adjoint(uObject.uObjectTransform) * (adjoint(transform) * normalize(baseNormal));
    var normal = normalize(adjoint(uGlobal.uModelView) * instanceNormal);
    #if defined(dFlipSided)
        if (uMaterial.uDoubleSided == 0u) {
            normal = -normal;
        }
    #endif
    out.vNormal = normal;

    #if defined(dSolidInterior)
        if (uDraw.uSolidInteriorPass != 0) {
            // keep the back faces of the cap passes in front of the far plane
            // in front of the far plane (clip z is reversed)
            out.position.z = max(out.position.z, out.position.w * 0.0001);
        }
    #endif
    ${clip_instance_wgsl}
    return out;
}

@fragment
fn fragmentMain(in: VertexOutput, @builtin(front_facing) frontFacing: bool) -> FragmentOutput {
    var out: FragmentOutput;
    ${clip_flag_wgsl('in.vMarkerClipping.y')}

    // derivatives in uniform control flow; framebuffer y points down, so dpdy has the opposite sign of GL's dFdy
    let fdx = dpdx(in.vViewPosition);
    let fdy = dpdy(in.vViewPosition);

    #if defined(dSolidInterior)
        // solid interior caps: the back faces seen through the cut (near plane or clip object), drawn where the stencil
        // of the mark pass (\`uSolidInteriorPass\` 2) counts more back than front faces, at the cut (pass 1)
        var fragmentDepth = in.position.z;
        let capPass = uDraw.uSolidInteriorPass != 0;
        var viewPosition = in.vViewPosition;
        var modelPosition = in.vModelPosition;
        if (capPass) {
            let nearZ = -uGlobal.uNear * 1.0001;
            let vp = in.vViewPosition;
            let nearPosition = vec3<f32>(mix(vp.xy * (nearZ / vp.z), vp.xy, uGlobal.uIsOrtho), nearZ);
            var s = 0.0;
            #if defined(dClipObjects)
                if (uDraw.uSolidInteriorClip >= 0) {
                    // exempt parts are not cut by this clip object, so they neither count nor fill
                    if (clipIgnored(uDraw.uSolidInteriorClip, clipFlag)) {
                        discard;
                    }
                    let nearModelPosition = (uGlobal.uInvView * vec4<f32>(nearPosition, 1.0)).xyz;
                    s = clipCapExit(nearModelPosition / uGlobal.uModelScale, in.vModelPosition / uGlobal.uModelScale, uGlobal.uDepthBack != 0u);
                    if (s < 0.0 || s > 1.0) {
                        discard;
                    }
                }
            #endif
            if (uDraw.uSolidInteriorPass == 2) {
                // stencil marks only
                out.fragDepth = fragmentDepth;
                return out;
            }
            viewPosition = mix(nearPosition, in.vViewPosition, s);
            modelPosition = (uGlobal.uInvView * vec4<f32>(viewPosition, 1.0)).xyz;
            fragmentDepth = mix(calcDepth(viewPosition), in.position.z, 0.0001);
            // beyond the far plane (depth is reversed)
            if (fragmentDepth < 0.0) {
                discard;
            }
        }
        out.fragDepth = fragmentDepth;
        ${clip_pixel_wgsl('modelPosition')}
        // after the mark pass returned (it needs every face) and at the cap position
        if (fadeLod(in.position, modelPosition)) {
            discard;
        }
    #else
        if (fadeLod(in.position, in.vModelPosition)) {
            discard;
        }
        ${clip_pixel_wgsl('in.vModelPosition')}

        let fragmentDepth = in.position.z;
        let modelPosition = in.vModelPosition;
        let viewPosition = in.vViewPosition;
    #endif

    var interior = !frontFacing;
    #if defined(dSolidInterior)
        // the fill may draw front faces (reflected instances), a cap is always interior
        #if defined(dRenderVariant_depth)
            // a cap is the visible surface, so the depth passes must not discard it as interior
            if (capPass) {
                interior = false;
            }
        #else
            if (capPass) {
                interior = true;
            }
        #endif
    #endif

    #if defined(dFlatShaded)
        var normal = normalize(cross(fdx, fdy));
    #else
        var normal = -normalize(in.vNormal);
        if (uMaterial.uDoubleSided != 0u) {
            normal *= select(-1.0, 1.0, frontFacing);
        }
    #endif
    #if defined(dFlipSided)
        normal = -normal;
    #endif
    #if defined(dSolidInterior)
        if (capPass) {
            normal = vec3<f32>(0.0, 0.0, -1.0);
            #if defined(dClipObjects)
                if (uDraw.uSolidInteriorClip >= 0) {
                    let invView = uGlobal.uInvView;
                    let invView3 = mat3x3<f32>(invView[0].xyz, invView[1].xyz, invView[2].xyz);
                    normal = normalize(clipCapNormal(modelPosition / uGlobal.uModelScale) * invView3);
                }
            #endif
        }
    #endif

    ${assign_material_wgsl}
    ${apply_occlusion_wgsl}
    ${check_transparency_wgsl}

    #if defined(dRenderVariant_pick)
        ${pick_output_wgsl}
        #if defined(dSolidInterior)
            if (capPass) {
                // PickingId.Null (white, the clear): the cap picks the whole instance
                out.group = vec4<f32>(1.0);
            }
        #endif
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
            ${tracing_output_wgsl('normal')}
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
