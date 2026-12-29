/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { BufferUsage, MapMode, ShaderStage, TextureUsage } from './constants.js';

/** the draws of the probe's bundle, a pixel each */
const ProbeDraws = 4;

const ProbeShader = /* wgsl */ `
@group(0) @binding(0) var<uniform> uA: vec4<f32>;
@group(1) @binding(0) var<uniform> uB: vec4<f32>;

@vertex
fn vertexMain(@builtin(vertex_index) v: u32, @builtin(instance_index) i: u32) -> @builtin(position) vec4<f32> {
    let p = array(vec2<f32>(0.0, 0.0), vec2<f32>(2.0, 0.0), vec2<f32>(0.0, 2.0));
    return vec4<f32>((f32(i) + p[v].x * 0.5) / ${ProbeDraws}.0 * 2.0 - 1.0, p[v].y * 2.0 - 1.0, 0.5, 1.0);
}

@fragment
fn fragmentMain() -> @location(0) vec4<f32> {
    return uA * uB;
}
`;

/**
 * Whether all draws of a render bundle keep their dynamic offsets. Safari up to 27.2 (iOS) forgets them after each draw
 * recorded, so the draws after it read their uniforms at offset 0 until bind groups are set again (WebKit bug 330069,
 * fixed in 326480@main); encoded into the pass they are right. Draws of merged objects (one for each class or level,
 * nothing set in between) went missing so once a view rested and was replayed. Draws of one pipeline into a pixel each,
 * zeros at offset 0, the colors read back; false where the probe fails.
 */
export async function testBundleDraws(device: GPUDevice): Promise<boolean> {
  const destroyable: { destroy(): void }[] = [];
  try {
    const uniforms = device.createBuffer({ size: 512, usage: BufferUsage.UNIFORM | BufferUsage.COPY_DST });
    destroyable.push(uniforms);
    device.queue.writeBuffer(uniforms, 256, new Float32Array([1, 1, 1, 1]));
    // as reproduced on the device and as our programs bind: uniform buffers at dynamic offsets in two groups
    const groupLayout = device.createBindGroupLayout({
      entries: [
        {
          binding: 0,
          visibility: ShaderStage.FRAGMENT,
          buffer: { type: 'uniform', hasDynamicOffset: true, minBindingSize: 16 },
        },
      ],
    });
    const group = device.createBindGroup({
      layout: groupLayout,
      entries: [{ binding: 0, resource: { buffer: uniforms, size: 16 } }],
    });
    const module = device.createShaderModule({ code: ProbeShader, label: 'bundle draws probe' });
    const colorFormat: GPUTextureFormat = 'rgba8unorm';
    const depthFormat: GPUTextureFormat = 'depth24plus-stencil8';
    const pipeline = await device.createRenderPipelineAsync({
      layout: device.createPipelineLayout({ bindGroupLayouts: [groupLayout, groupLayout] }),
      vertex: { module, entryPoint: 'vertexMain' },
      fragment: { module, entryPoint: 'fragmentMain', targets: [{ format: colorFormat }] },
      primitive: { topology: 'triangle-list' },
      depthStencil: { format: depthFormat, depthWriteEnabled: true, depthCompare: 'greater-equal' },
      label: 'bundle draws probe',
    });

    const bundleEncoder = device.createRenderBundleEncoder({
      colorFormats: [colorFormat],
      depthStencilFormat: depthFormat,
    });
    bundleEncoder.setPipeline(pipeline);
    bundleEncoder.setBindGroup(0, group, [256]);
    bundleEncoder.setBindGroup(1, group, [256]);
    for (let i = 0; i < ProbeDraws; ++i) bundleEncoder.draw(3, 1, 0, i);
    const bundle = bundleEncoder.finish();

    const usage = TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC;
    const color = device.createTexture({ size: [ProbeDraws, 1], format: colorFormat, usage });
    const depthTexture = device.createTexture({ size: [ProbeDraws, 1], format: depthFormat, usage });
    // a row of a copy is aligned to 256 bytes
    const readback = device.createBuffer({ size: 256, usage: BufferUsage.COPY_DST | BufferUsage.MAP_READ });
    destroyable.push(color, depthTexture, readback);
    const encoder = device.createCommandEncoder();
    const pass = encoder.beginRenderPass({
      colorAttachments: [{ view: color.createView(), clearValue: [0, 0, 0, 0], loadOp: 'clear', storeOp: 'store' }],
      depthStencilAttachment: {
        view: depthTexture.createView(),
        depthClearValue: 0,
        depthLoadOp: 'clear',
        depthStoreOp: 'store',
        stencilClearValue: 0,
        stencilLoadOp: 'clear',
        stencilStoreOp: 'store',
      },
    });
    pass.executeBundles([bundle]);
    pass.end();
    encoder.copyTextureToBuffer({ texture: color }, { buffer: readback, bytesPerRow: 256 }, [ProbeDraws, 1]);
    device.queue.submit([encoder.finish()]);

    await readback.mapAsync(MapMode.READ);
    const pixels = new Uint8Array(readback.getMappedRange(), 0, ProbeDraws * 4);
    let drawn = 0;
    for (let i = 0; i < ProbeDraws; ++i) if (pixels[i * 4] === 255) drawn += 1;
    readback.unmap();
    return drawn === ProbeDraws;
  } catch {
    return false;
  } finally {
    for (const d of destroyable) d.destroy();
  }
}
