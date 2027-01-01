/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { GridAreaBins, GridAreaDepths, GridAreaLines } from '@molstar/core/math/geometry/grid-levels';

/**
 * A thread per point of the coarser level (`uCoarserDim`): the mean of the finer points within a step about it, at most
 * three an axis (`getCoarserWeights`)
 */
export const grid_levels_coarser_wgsl = /* wgsl */ `
struct Weights {
    first: i32,
    weights: vec3<f32>,
}

fn getWeights(i: i32, n: i32, m: i32) -> Weights {
    var step = 1.0;
    if (n != m) {
        step = select(f32(n - 1) / f32(m - 1), f32(n) / f32(m), uParams.uPeriodic != 0u);
    }
    var from_ = (f32(i) - 0.5) * step;
    var to = (f32(i) + 0.5) * step;
    if (uParams.uPeriodic == 0u) {
        from_ = max(from_, -0.5);
        to = min(to, f32(n) - 0.5);
    }
    let first = floor(from_ + 0.5);
    let j = first + vec3<f32>(0.0, 1.0, 2.0);
    let w = max(vec3<f32>(0.0), min(vec3<f32>(to), j + 0.5) - max(vec3<f32>(from_), j - 0.5));
    return Weights(i32(first), w / (w.x + w.y + w.z));
}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = vec3<i32>(uParams.uDim);
    let m = vec3<i32>(uParams.uCoarserDim);
    let p = vec3<i32>(id);
    if (any(p >= m)) {
        return;
    }
    let strides = vec3<i32>(uParams.uStrides);
    let x = getWeights(p.x, n.x, m.x);
    let y = getWeights(p.y, n.y, m.y);
    let z = getWeights(p.z, n.z, m.z);
    let first = vec3<i32>(x.first, y.first, z.first);
    var sum = 0.0;
    for (var c = 0; c < 3; c++) {
        for (var b = 0; b < 3; b++) {
            for (var a = 0; a < 3; a++) {
                let w = x.weights[a] * y.weights[b] * z.weights[c];
                if (w > 0.0) {
                    let q = (first + vec3<i32>(a, b, c) + n) % n;
                    sum += w * inValues[q.x * strides.x + q.y * strides.y + q.z * strides.z];
                }
            }
        }
    }
    outValues[p.x + m.x * (p.y + m.y * p.z)] = sum;
}
`;

/**
 * A thread per line of sight, along x, y, then z (`countGridArea`): its largest value in each slab, then per depth
 * counted by value from word `uFirst` on
 */
export const grid_levels_area_wgsl = /* wgsl */ `
const Lines = ${GridAreaLines}u;
const Depths = ${GridAreaDepths}u;
const Slabs = ${1 << (GridAreaDepths - 1)}u;
const Bins = ${GridAreaBins}u;

var<private> corners: vec4<i32>;
var<private> weights: vec4<f32>;

fn readLine(offset: i32) -> f32 {
    return dot(weights, vec4<f32>(
        inValues[corners.x + offset], inValues[corners.y + offset],
        inValues[corners.z + offset], inValues[corners.w + offset],
    ));
}

fn getPlace(i: u32, j: u32) -> f32 {
    return (f32(i) + fract(f32(j) * 0.6180339887498949)) / f32(Lines);
}

fn getBin(value: f32) -> u32 {
    let x = (value - uParams.uMean) * uParams.uScale;
    let a = abs(x);
    let t = log(a + sqrt(a * a + 1.0)) * uParams.uBinScale;
    let bin = f32(Bins / 2u) + select(t, -t, x < 0.0);
    return min(u32(clamp(bin, 0.0, f32(Bins))), Bins - 1u);
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let k = id.x / (Lines * Lines);
    if (k >= 3u) {
        return;
    }
    let l = id.x % (Lines * Lines);
    let i = l % Lines;
    let j = l / Lines;
    let p = (k + 1u) % 3u;
    let q = (k + 2u) % 3u;
    let n = vec3<i32>(uParams.uDim);
    let strides = vec3<i32>(uParams.uStrides);
    let cells = select(n - 1, n, uParams.uPeriodic != 0u);
    let x = getPlace(i, j) * f32(cells[p]);
    let y = getPlace(j, i) * f32(cells[q]);
    let x0 = i32(x);
    let y0 = i32(y);
    let x1 = min(x0 + 1, cells[p]) % n[p];
    let y1 = min(y0 + 1, cells[q]) % n[q];
    let u = x - f32(x0);
    let v = y - f32(y0);
    corners = vec4<i32>(x0, x1, x0, x1) * strides[p] + vec4<i32>(y0, y0, y1, y1) * strides[q];
    // the largest on the enclosed side: the values' sign turned for the side below
    let side = select(1.0, -1.0, uParams.uScale < 0.0);
    weights = side * vec4<f32>((1.0 - u) * (1.0 - v), u * (1.0 - v), (1.0 - u) * v, u * v);

    let depth = cells[k];
    var at = 0;
    var plane = readLine(0);
    var next = plane;
    if (depth > 0) {
        next = readLine((1 % n[k]) * strides[k]);
    }
    var largest: array<f32, Slabs>;
    for (var s = 0u; s < Slabs; s++) {
        let start = f32(s) * f32(depth) / f32(Slabs);
        let end = f32(s + 1u) * f32(depth) / f32(Slabs);
        while (f32(at + 1) <= start && at + 1 < depth) {
            at++;
            plane = next;
            next = readLine(((at + 1) % n[k]) * strides[k]);
        }
        var m = mix(plane, next, start - f32(at));
        while (f32(at + 1) < end) {
            at++;
            plane = next;
            next = readLine(((at + 1) % n[k]) * strides[k]);
            m = max(m, plane);
        }
        largest[s] = max(m, mix(plane, next, end - f32(at)));
    }

    for (var d = i32(Depths) - 1; d >= 0; d--) {
        let first = u32(uParams.uFirst) + u32(d) * Bins;
        for (var s = 0u; s < (1u << u32(d)); s++) {
            atomicAdd(&counts[first + getBin(side * largest[s])], 1u);
        }
        // a depth's slabs from the next one's, two each
        for (var s = 0u; s + 1u < (1u << u32(d)); s += 2u) {
            largest[s / 2u] = max(largest[s], largest[s + 1u]);
        }
    }
}
`;
