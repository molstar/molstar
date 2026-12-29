/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { CulledData } from '../../culled-data.js';
import { SharedCellBits } from '../../compute/cell-cull.js';
import { GroupInstances } from '../../compute/instance-groups.js';
import { PlacedCells, SceneCellBoxWords } from '../../compute/scene-cells.js';
import { instance_segment_wgsl } from './cell-cull.wgsl.js';

/** A float's bits ordered as unsigned integers (`atomicMax` on them the float's max), and back */
const ordered_bits_wgsl = /* wgsl */ `
fn orderedBits(x: f32) -> u32 {
    let b = bitcast<u32>(x);
    return select(b | 0x80000000u, ~b, (b & 0x80000000u) != 0u);
}
fn orderedFloat(u: u32) -> f32 {
    return bitcast<f32>(select(~u, u & 0x7fffffffu, (u & 0x80000000u) != 0u));
}
`;

/**
 * Per instance (see `scene-cells.ts`): its sphere (its segment's invariant sphere by its transform, the radius by the
 * largest scale, as the culling's `instanceSphere`), its cell in its segment's class's grid by its center, or where
 * another object's build put it (`PlacedCells`); the cell's box grown by it: the min as the max of the inverted bits
 * (the boxes start zeroed). Where the instances are tested by groups (`instance-groups.ts`), a workgroup's: its sphere
 * from the box of its instances' as a cell's
 */
export const scene_cell_bin_wgsl = /* wgsl */ `
${ordered_bits_wgsl}
${CulledData.wgsl('data')}
${instance_segment_wgsl}
var<workgroup> wgBox: array<atomic<u32>, ${SceneCellBoxWords}>;
fn binInstance(i: u32) {
    let place = instanceSegment(i);
    let segment = place.x;
    let s = segmentData[segment * 4u];
    // the transform's rows (\`affine-rows.ts\`)
    let slot = place.y;
    let rows = culledRows(slot);
    let r0 = rows[0];
    let r1 = rows[1];
    let r2 = rows[2];
    let center = vec3<f32>(dot(r0.xyz, s.xyz) + r0.w, dot(r1.xyz, s.xyz) + r1.w, dot(r2.xyz, s.xyz) + r2.w);
    let c0 = vec3<f32>(r0.x, r1.x, r2.x);
    let c1 = vec3<f32>(r0.y, r1.y, r2.y);
    let c2 = vec3<f32>(r0.z, r1.z, r2.z);
    let radius = s.w * sqrt(max(dot(c0, c0), max(dot(c1, c1), dot(c2, c2))));

    let at = select(i, slot, uParams.uSharedCells != 0);
    let k = cellClasses[segment];
    var cell = 0u;
    if (k == ${PlacedCells}u) {
        cell = instanceCells[at] & ${2 ** SharedCellBits - 1}u;
    } else {
        let grid = uParams.uSceneGrids[k];
        let n = vec3<i32>(grid.yzw);
        let g = clamp(vec3<i32>(floor((center - uParams.uSceneMin.xyz) * grid.x)), vec3<i32>(0), n - 1);
        cell = u32(uParams.uSceneFirsts[k]) + u32(g.x + n.x * (g.y + n.y * g.z));
        instanceCells[at] = cell;
    }

    let q = cell * ${SceneCellBoxWords}u;
    atomicMax(&cellBoxes[q], ~orderedBits(center.x));
    atomicMax(&cellBoxes[q + 1u], ~orderedBits(center.y));
    atomicMax(&cellBoxes[q + 2u], ~orderedBits(center.z));
    atomicMax(&cellBoxes[q + 3u], orderedBits(center.x));
    atomicMax(&cellBoxes[q + 4u], orderedBits(center.y));
    atomicMax(&cellBoxes[q + 5u], orderedBits(center.z));
    // radii are not negative: their bits ordered as they are
    atomicMax(&cellBoxes[q + 6u], bitcast<u32>(max(radius, 0.0)));
    if (uParams.uGroups != 0) {
        atomicMax(&wgBox[0], ~orderedBits(center.x));
        atomicMax(&wgBox[1], ~orderedBits(center.y));
        atomicMax(&wgBox[2], ~orderedBits(center.z));
        atomicMax(&wgBox[3], orderedBits(center.x));
        atomicMax(&wgBox[4], orderedBits(center.y));
        atomicMax(&wgBox[5], orderedBits(center.z));
        atomicMax(&wgBox[6], bitcast<u32>(max(radius, 0.0)));
    }
}
fn groupValue(k: u32) -> u32 {
    return atomicLoad(&wgBox[k]);
}
@compute @workgroup_size(WorkgroupSizeX)
fn main(
    @builtin(global_invocation_id) id: vec3<u32>,
    @builtin(local_invocation_index) local: u32,
    @builtin(num_workgroups) groups: vec3<u32>,
) {
    // rows of workgroups past the per-dimension limit (\`getDispatchSize\`)
    let i = id.x + id.y * groups.x * WorkgroupSizeX;
    let valid = i < u32(uParams.uInstanceCount);
    if (valid) {
        binInstance(i);
    }
    if (uParams.uGroups != 0) {
        workgroupBarrier();
        if (local == 0u && valid) {
            let lo = vec3<f32>(orderedFloat(~groupValue(0u)), orderedFloat(~groupValue(1u)), orderedFloat(~groupValue(2u)));
            let hi = vec3<f32>(orderedFloat(groupValue(3u)), orderedFloat(groupValue(4u)), orderedFloat(groupValue(5u)));
            groupSpheres[i / ${GroupInstances}u] =
                vec4<f32>((lo + hi) * 0.5, length((hi - lo) * 0.5) + bitcast<f32>(groupValue(6u)));
        }
    }
}
`;

/**
 * Per cell: its sphere from its box (\`Sphere3D.fromBox3D\`) expanded by its largest radius; an empty cell (its max
 * still zero: no float's ordered bits are) a negative radius
 */
export const scene_cell_spheres_wgsl = /* wgsl */ `
${ordered_bits_wgsl}
@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
    // rows of workgroups past the per-dimension limit (\`getDispatchSize\`)
    let cell = id.x + id.y * groups.x * WorkgroupSizeX;
    if (cell >= u32(uParams.uCellCount)) {
        return;
    }
    let q = cell * ${SceneCellBoxWords}u;
    if (cellBoxes[q + 3u] == 0u) {
        cellSpheres[cell] = vec4<f32>(0.0, 0.0, 0.0, -1.0);
        return;
    }
    let lo = vec3<f32>(orderedFloat(~cellBoxes[q]), orderedFloat(~cellBoxes[q + 1u]), orderedFloat(~cellBoxes[q + 2u]));
    let hi = vec3<f32>(orderedFloat(cellBoxes[q + 3u]), orderedFloat(cellBoxes[q + 4u]), orderedFloat(cellBoxes[q + 5u]));
    cellSpheres[cell] = vec4<f32>((lo + hi) * 0.5, length((hi - lo) * 0.5) + bitcast<f32>(cellBoxes[q + 6u]));
}
`;
