/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParticleBondBlockSites } from '@molstar/model/model/particles/particle-packed-bonds';

/** Per block of sites its bonds (`ParticlePackedBonds`), two sites each, into `dst` (see `packed-bonds.ts`) */
export const packed_bonds_wgsl = /* wgsl */ `
/** the byte of the stream read next */
var<private> streamAt: u32;

fn readVarint() -> u32 {
    var v = 0u;
    for (var shift = 0u; shift < 32u; shift += 7u) {
        let byte = (src[u32(uParams.uStreamOffset) + (streamAt >> 2u)] >> ((streamAt & 3u) * 8u)) & 0xffu;
        streamAt += 1u;
        v |= (byte & 0x7fu) << shift;
        if (byte < 0x80u) {
            break;
        }
    }
    return v;
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
    // rows of workgroups past the per-dimension limit (\`getDispatchSize\`)
    let block = id.x + id.y * groups.x * WorkgroupSizeX;
    if (block >= u32(uParams.uBlockCount)) {
        return;
    }
    let bondCount = u32(uParams.uBondCount);
    var bond = src[block * 2u];
    streamAt = src[block * 2u + 1u];
    let first = block * ${ParticleBondBlockSites}u;
    let end = min(first + ${ParticleBondBlockSites}u, u32(uParams.uSiteCount));
    for (var s = first; s < end; s += 1u) {
        var n = (src[u32(uParams.uCountsOffset) + (s >> 4u)] >> ((s & 15u) * 2u)) & 3u;
        if (n == 3u) {
            n += readVarint();
        }
        for (var k = 0u; k < n && bond < bondCount; k += 1u) {
            let o = u32(uParams.uOutOffset) + bond * 2u;
            dst[o] = s;
            dst[o + 1u] = s + readVarint();
            bond += 1u;
        }
    }
}
`;
