/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/** Volume values, the cell grid and the marching cubes case of a cell, shared by the marching cubes kernels */
export const mc_common_wgsl = /* wgsl */ `
// cube corners and the corners of the 12 edges, as the WebGL isosurface
const Corners = array<vec3<i32>, 8>(
    vec3<i32>(0, 0, 0), vec3<i32>(1, 0, 0), vec3<i32>(1, 1, 0), vec3<i32>(0, 1, 0),
    vec3<i32>(0, 0, 1), vec3<i32>(1, 0, 1), vec3<i32>(1, 1, 1), vec3<i32>(0, 1, 1)
);
const EdgeCorners = array<vec2<u32>, 12>(
    vec2<u32>(0u, 1u), vec2<u32>(1u, 2u), vec2<u32>(2u, 3u), vec2<u32>(3u, 0u),
    vec2<u32>(4u, 5u), vec2<u32>(5u, 6u), vec2<u32>(6u, 7u), vec2<u32>(7u, 4u),
    vec2<u32>(0u, 4u), vec2<u32>(1u, 5u), vec2<u32>(2u, 6u), vec2<u32>(3u, 7u)
);

#if defined(dSegments)
    /**
     * Of a batch's units extracted together (\`dSegments\`): the unit of the invocation's brick (\`gridPoint\`), its
     * grid and its grid's first brick in the bricks' grid
     */
    var<private> gGridDim: vec3<i32>;
    var<private> gOrigin: vec3<i32>;
#endif

/** the points of the grid per axis: of the invocation's unit with \`dSegments\` */
fn gridDim() -> vec3<i32> {
    #if defined(dSegments)
        return gGridDim;
    #else
        return uParams.uGridDim;
    #endif
}

#if defined(dInput_bricks)
    /**
     * Bricks of 8³ points (\`gl/compute/molecular-surface.ts\`): the storage index of point \`p\`, its brick's slot times
     * 8³ plus its index in the brick, -1 where its brick is not kept. A kept brick holds every point the marching
     * cubes read of a crossed edge or a cell with the surface: an edge to a point not kept is not crossed, a cell with
     * such a corner has no surface. With \`dBrickSegment\` \`p\` of a unit's grid at \`uBrickOrigin\` of the bricks', with
     * \`dSegments\` at its unit's (\`gOrigin\`)
     */
    fn brickSlot(p: vec3<i32>) -> i32 {
        let local = p / 8;
        #if defined(dSegments)
            let b = local + gOrigin;
        #elif defined(dBrickSegment)
            let b = local + uParams.uBrickOrigin;
        #else
            let b = local;
        #endif
        let dim = uParams.uBrickDim;
        let t = brickMeta[2u + u32(b.x + b.y * dim.x + b.z * dim.x * dim.y)];
        if (t == 0u) {
            return -1;
        }
        let l = p - local * 8;
        return i32((t - 1u) * 512u + u32(l.x + l.y * 8 + l.z * 64));
    }
#endif

/** the value at grid position \`p\`, clamped to the grid (buffers: wrapped into the data, at most one point larger) */
fn value(p: vec3<i32>) -> f32 {
    let q = clamp(p, vec3<i32>(0), gridDim() - 1);
    #if defined(dInput_bricks)
        let s = brickSlot(q);
        // not read by a crossed edge or a cell with the surface (see \`brickSlot\`)
        if (s < 0) {
            return uParams.uIsoValue + 1e6;
        }
        return bitcast<f32>(brickData[u32(s)]);
    #elif defined(dInput_buffer)
        let d = uParams.uDataDim;
        return volume[dot(select(q, q - d, q >= d), uParams.uStrides)];
    #else
        let v = textureLoad(tVolume, q, 0);
        #if defined(dChannel_red)
            return v.r;
        #else
            return v.a;
        #endif
    #endif
}

/** the case of the cell at \`c\`: a bit per corner at or below the iso value, 0 for the inside of the surface */
fn cubeCase(c: vec3<i32>) -> u32 {
    var k = 0u;
    for (var i = 0u; i < 8u; i++) {
        #if defined(dInput_bricks)
            if (brickSlot(c + Corners[i]) < 0) {
                return 0u;
            }
        #endif
        if (value(c + Corners[i]) <= uParams.uIsoValue) {
            k |= 1u << i;
        }
    }
    return select(k, 0u, k == 255u);
}

fn cellIndex(c: vec3<u32>, cells: vec3<u32>) -> u32 {
    return c.x + c.y * cells.x + c.z * cells.x * cells.y;
}
`;

/** The gradient normal of the emit kernel */
export const mc_vertex_wgsl = /* wgsl */ `
fn gradientNormal(p: vec3<i32>) -> vec3<f32> {
    let g = vec3<f32>(
        value(p - vec3<i32>(1, 0, 0)) - value(p + vec3<i32>(1, 0, 0)),
        value(p - vec3<i32>(0, 1, 0)) - value(p + vec3<i32>(0, 1, 0)),
        value(p - vec3<i32>(0, 0, 1)) - value(p + vec3<i32>(0, 0, 1))
    );
    // a flat neighbourhood has no gradient (\`normalize\` of a zero vector is NaN): no normal, as the callers check
    if (all(g == vec3<f32>(0.0))) {
        return vec3<f32>(0.0);
    }
    return -normalize(g);
}
`;
