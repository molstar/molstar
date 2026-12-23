/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getLodBase, getSpacingHalvings, LodPixelPresets, spacing_wgsl } from '@molstar/graphics/gl/lod-pixels';
import { WebGPU } from './webgpu-module.js';

// A template copy's coarse level in WGSL (`spacingHalvings` of `spacingAllowance`, the paged cull's) compiled and run on
// Dawn: the CPU's (`getSpacingHalvings`, the copy buckets') where a level starts and a float either side, and around the
// pixel size's first `y` (none under it), at every preset.

const Pixels = 4;
const Most = 8;

const kernel = `
@group(0) @binding(0) var<storage, read> inputs: array<vec2<f32>>;
@group(0) @binding(1) var<storage, read_write> results: array<u32>;
@group(0) @binding(2) var<uniform> base: vec4<f32>;
${spacing_wgsl}
@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = id.x;
    if (i >= arrayLength(&inputs)) {
        return;
    }
    let spacing = inputs[i].x;
    let y = inputs[i].y;
    results[i] = spacingHalvings(spacing, spacingAllowance(y, ${Pixels}.0, base.x), ${Most}u);
}
`;

/** WebGPU's buffer usage and map mode flags (the spec's: Node.js has no globals of them) */
const Usage = { MapRead: 0x1, CopySrc: 0x4, CopyDst: 0x8, Uniform: 0x40, Storage: 0x80 };
const MapRead = 0x1;

/** the f32 next to `y` towards `dir` (+1 up, −1 down) */
function nextFloat(y: number, dir: number) {
  const f = new Float32Array([y]);
  const i = new Int32Array(f.buffer);
  i[0] += dir;
  return f[0];
}

describe.skipIf(!WebGPU.module)("a copy's coarse level in WGSL on WebGPU", () => {
  it("is the CPU's where each level starts and a float either side, at every preset", async () => {
    // `gpu` kept alive while its device is in use (collecting it crashes Dawn's Node.js bindings)
    const gpu = WebGPU.module!.create([]);
    const adapter = await gpu.requestAdapter();
    const device = await adapter!.requestDevice();
    try {
      const pipeline = device.createComputePipeline({
        layout: 'auto',
        compute: { module: device.createShaderModule({ code: kernel }), entryPoint: 'main' },
      });
      const misses: string[] = [];
      let checked = 0;
      for (const pixelSize of Object.values(LodPixelPresets)) {
        const y0 = getLodBase(pixelSize);
        const inputs: number[] = [];
        const add = (spacing: number, y: number) => {
          for (const v of [nextFloat(y, -1), Math.fround(y), nextFloat(y, 1)]) inputs.push(spacing, v);
        };
        for (const spacing of [0.25, 1, 1.7, 3.3]) {
          add(spacing, y0);
          // level l from where 4 px of the Å a pixel covers are its spacing, `spacing · 2^l`
          for (let l = 1; l <= Most; ++l) add(spacing, (Math.fround(spacing) * 2 ** l) / Pixels);
        }
        const data = Float32Array.from(inputs);
        const input = device.createBuffer({ size: data.byteLength, usage: Usage.Storage | Usage.CopyDst });
        device.queue.writeBuffer(input, 0, data.buffer, data.byteOffset, data.byteLength);
        const count = data.length / 2;
        const size = count * 4;
        const results = device.createBuffer({ size, usage: Usage.Storage | Usage.CopySrc });
        const read = device.createBuffer({ size, usage: Usage.MapRead | Usage.CopyDst });
        const uniform = device.createBuffer({ size: 16, usage: Usage.Uniform | Usage.CopyDst });
        device.queue.writeBuffer(uniform, 0, Float32Array.of(y0, 0, 0, 0));
        const bindGroup = device.createBindGroup({
          layout: pipeline.getBindGroupLayout(0),
          entries: [input, results, uniform].map((buffer, binding) => ({ binding, resource: { buffer } })),
        });
        const encoder = device.createCommandEncoder();
        const pass = encoder.beginComputePass();
        pass.setPipeline(pipeline);
        pass.setBindGroup(0, bindGroup);
        pass.dispatchWorkgroups(Math.ceil(count / 64));
        pass.end();
        encoder.copyBufferToBuffer(results, 0, read, 0, size);
        device.queue.submit([encoder.finish()]);
        await read.mapAsync(MapRead);
        const out = new Uint32Array(read.getMappedRange().slice(0));
        read.unmap();
        for (let i = 0; i < count; ++i) {
          const cpu = getSpacingHalvings(data[i * 2], data[i * 2 + 1], Pixels, y0, Most);
          if (out[i] !== cpu)
            misses.push(`D ${pixelSize} s ${data[i * 2]} y ${data[i * 2 + 1]}: gpu ${out[i]} cpu ${cpu}`);
          ++checked;
        }
        for (const buffer of [input, results, read, uniform]) buffer.destroy();
      }
      expect(misses).toEqual([]);
      expect(checked).toBe(Object.keys(LodPixelPresets).length * 4 * (Most + 1) * 3);
    } finally {
      device.destroy();
      expect(gpu).toBeDefined();
    }
  });
});
