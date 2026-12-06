/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { IsosurfaceTableHeader, IsosurfaceTablePageShift } from '../../compute/marching-cubes/page-size.js';
import { iso_vertex_wgsl } from './chunks/iso-vertex.wgsl.js';

/**
 * A smoothed layer's value per vertex and instance of a mesh (`vertexInstance`), sampled from its grid as the mesh
 * shaders sample a grid (`texture3dFrom2dLinear`, a linear filter at the cells' corners: here by hand, the atlas in a
 * storage buffer, `gridBilinear`), written into `outData` from element `uOutOffset`: element `instance * uVertexCount + vertex`, instances not reached (`reached`) zero. A point whose
 * trilinear cells are not all in the grid reads 0 (a grid may be sized to where the layer is non-zero, a cell of zeros
 * around it; another slice's cells otherwise). `rgba8` one `u32`
 * an element (`dItemSize_4`); `r8` four elements a `u32` (low byte first), a thread a word, the bytes of the words at
 * the range's ends outside it kept
 */
export const layer_sample_vertices_wgsl = layerSampleWgsl(/* wgsl */ `
/** a vertex's position in the mesh's space: of \`positions\` (xyz per vertex, the mesh's from \`uVertexOffset\`) */
fn vertexPosition(vertex: u32) -> vec4<f32> {
    let o = (u32(uParams.uVertexOffset) + vertex) * 3u;
    return vec4<f32>(positions[o], positions[o + 1u], positions[o + 2u], 1.0);
}
`);

/**
 * \`layer-sample-vertices\` of a surface in a vertex arena (\`layer-sample-arena-vertices\`): its vertex \`i\` (the
 * element's index in the surface, \`isoLocalIndex\` of its slot) at the slot of its table's page \`i >> shift\`, as the
 * emit wrote it; \`uVertexCount\` an upper bound (the surface's reserved pages' vertices, the count on the GPU), the
 * elements of vertices past its count zero
 */
export const layer_sample_arena_vertices_wgsl = layerSampleWgsl(/* wgsl */ `
${iso_vertex_wgsl('table', 'vertices', 'u32(uParams.uTableBase)')}

/** a vertex's position in the surface's space, w 0 past its count (none there) */
fn vertexPosition(vertex: u32) -> vec4<f32> {
    let base = u32(uParams.uTableBase);
    // the table's header: its vertex count (word 0), its pages (1), its arena's page shift
    if (vertex >= table[base]) {
        return vec4<f32>(0.0);
    }
    let shift = table[base + ${IsosurfaceTablePageShift}u];
    let page = vertex >> shift;
    if (page >= table[base + 1u]) {
        return vec4<f32>(0.0);
    }
    let slot = (table[base + ${IsosurfaceTableHeader}u + page] << shift) | (vertex & ((1u << shift) - 1u));
    return vec4<f32>(isoPosition(slot), 1.0);
}
`);

function layerSampleWgsl(vertexSource: string) {
  return /* wgsl */ `
${vertexSource}

/** A texel of the atlas in \`grid\` (from word \`uGridOffset\`, a word a texel), clamped to its edges */
fn gridTexel(texel: vec2<i32>) -> vec4<f32> {
    let size = vec2<i32>(uParams.uGridTexDim);
    let t = clamp(texel, vec2<i32>(0), size - 1);
    return unpack4x8unorm(grid[u32(uParams.uGridOffset) + u32(t.y * size.x + t.x)]);
}

/** The atlas at \`p\` (in texels) filtered linearly, as a linear sampler clamped to the edges filters a texture */
fn gridBilinear(p: vec2<f32>) -> vec4<f32> {
    let q = p - 0.5;
    let f = floor(q);
    let w = q - f;
    let i = vec2<i32>(f);
    let a = mix(gridTexel(i), gridTexel(i + vec2<i32>(1, 0)), w.x);
    let b = mix(gridTexel(i + vec2<i32>(0, 1)), gridTexel(i + vec2<i32>(1, 1)), w.x);
    return mix(a, b, w.y);
}

fn sampleGrid(pos: vec3<f32>) -> vec4<f32> {
    let gridDim = uParams.uGridDim;
    let texDim = uParams.uGridTexDim;
    let zSlice0 = floor(pos.z * gridDim.z);
    // the tile of a slice in integers, as \`texture3dFrom2dLinear\`; the values at the cells' corners, a texel read at
    // its center half a cell on in x and y
    let width = i32(texDim.x);
    let start0 = i32(zSlice0) * i32(gridDim.x);
    let start1 = start0 + i32(gridDim.x);
    let column0 = f32(start0 % width);
    let row0 = f32(start0 / width);
    let column1 = f32(start1 % width);
    let row1 = f32(start1 / width);
    let offset = pos.xy * gridDim.xy + 0.5;
    let color0 = gridBilinear(vec2<f32>(column0, row0 * gridDim.y) + offset);
    let color1 = gridBilinear(vec2<f32>(column1, row1 * gridDim.y) + offset);
    return mix(color0, color1, abs(pos.z * gridDim.z - zSlice0));
}

fn valueAt(element: u32) -> vec4<f32> {
    let vertexCount = u32(uParams.uVertexCount);
    let instance = element / vertexCount;
    if (reached[u32(uParams.uReachedOffset) + instance] == 0u) {
        return vec4<f32>(0.0);
    }
    let local = vertexPosition(element % vertexCount);
    if (local.w == 0.0) {
        return vec4<f32>(0.0);
    }
    let position = (transforms[u32(uParams.uInstanceOffset) + instance] * local).xyz;
    let t = uParams.uGridTransform;
    let cell = t.w * (position - t.xyz);
    if (any(cell < vec3<f32>(0.0)) || any(cell > uParams.uGridDim - 1.0)) {
        return vec4<f32>(0.0);
    }
    return sampleGrid(cell / uParams.uGridDim);
}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
    let index = id.x + id.y * groups.x * WorkgroupSizeX;
    let count = u32(uParams.uVertexCount) * u32(uParams.uInstanceCount);
    let outOffset = u32(uParams.uOutOffset);
    #if defined(dItemSize_4)
        if (index >= count) {
            return;
        }
        outData[outOffset + index] = pack4x8unorm(valueAt(index));
    #else
        let first = outOffset / 4u;
        if (index >= (outOffset % 4u + count + 3u) / 4u) {
            return;
        }
        let word = first + index;
        let old = outData[word];
        var value = 0u;
        for (var b = 0u; b < 4u; b++) {
            let element = i32(word * 4u + b) - i32(outOffset);
            var byte = (old >> (8u * b)) & 255u;
            if (element >= 0 && u32(element) < count) {
                byte = u32(round(clamp(valueAt(u32(element)).r, 0.0, 1.0) * 255.0));
            }
            value = value | (byte << (8u * b));
        }
        outData[word] = value;
    #endif
}
`;
}
