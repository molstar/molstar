/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * The atoms of a batch's units as a field's kernels read them, from packed ones (`PackedAtoms`): a thread an atom,
 * its unit (`units`, three words of four a unit) the last one starting at or before it. Positions from the corner of the
 * unit's box, moved to its slab; the group the atom's index in its unit
 */
export const atoms_gather_wgsl = /* wgsl */ `
@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = id.x + id.y * workgroupCount.x * WorkgroupSizeX;
    if (i >= u32(uParams.uAtomCount)) {
        return;
    }
    var lo = 0u;
    var hi = u32(uParams.uUnitCount);
    while (hi - lo > 1u) {
        let mid = (lo + hi) / 2u;
        if (units[mid * 3u].x <= i) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    // its first atom here and in the packed ones, its first radius and their count
    let start = units[lo * 3u];
    let origin = bitcast<vec4<f32>>(units[lo * 3u + 1u]);
    let place = bitcast<vec4<f32>>(units[lo * 3u + 2u]);
    let local = i - start.x;
    let p = packed[start.y + local];
    let q = vec3<f32>(vec3<i32>(bitcast<i32>(p.x << 16u) >> 16u, bitcast<i32>(p.x) >> 16u, bitcast<i32>(p.y << 16u) >> 16u));
    let position = origin.xyz + q * origin.w;
    atoms[i] = vec4<f32>(position.xy, position.z + place.x, radii[start.z + min(p.y >> 16u, start.w - 1u)]);
    #if defined(dQuads)
        quads[i] = position.xy * place.yz;
    #endif
    #if defined(dGroups)
        groups[i] = f32(local);
    #endif
}
`;
