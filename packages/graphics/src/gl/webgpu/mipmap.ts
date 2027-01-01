/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/** Mip level count of a full chain for a `width` by `height` texture, a 3d one's of `depth` slices */
export function getMipLevelCount(width: number, height: number, depth = 1) {
  return Math.floor(Math.log2(Math.max(1, width, height, depth))) + 1;
}

const MipmapShader = /* wgsl */ `
struct VertexOutput {
    @builtin(position) position: vec4<f32>,
    @location(0) uv: vec2<f32>,
};

@vertex
fn vertexMain(@builtin(vertex_index) i: u32) -> VertexOutput {
    // one triangle covering the target
    let p = array<vec2<f32>, 3>(vec2<f32>(-1.0, -1.0), vec2<f32>(3.0, -1.0), vec2<f32>(-1.0, 3.0));
    var out: VertexOutput;
    out.position = vec4<f32>(p[i], 0.0, 1.0);
    out.uv = p[i] * vec2<f32>(0.5, -0.5) + 0.5;
    return out;
}

@group(0) @binding(0) var sLinear: sampler;
@group(0) @binding(1) var tSource: texture_2d<f32>;

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    return textureSampleLevel(tSource, sLinear, in.uv, 0.0);
}
`;

/** as `MipmapShader`, a slice of a 3d texture's level (the instance its index) */
const MipmapShader3d = /* wgsl */ `
struct VertexOutput {
    @builtin(position) position: vec4<f32>,
    @location(0) uvw: vec3<f32>,
};

@group(0) @binding(0) var sLinear: sampler;
@group(0) @binding(1) var tSource: texture_3d<f32>;

@vertex
fn vertexMain(@builtin(vertex_index) i: u32, @builtin(instance_index) slice: u32) -> VertexOutput {
    // one triangle covering the target
    let p = array<vec2<f32>, 3>(vec2<f32>(-1.0, -1.0), vec2<f32>(3.0, -1.0), vec2<f32>(-1.0, 3.0));
    let slices = max(1u, textureDimensions(tSource).z / 2u);
    var out: VertexOutput;
    out.position = vec4<f32>(p[i], 0.0, 1.0);
    out.uvw = vec3<f32>(p[i] * vec2<f32>(0.5, -0.5) + 0.5, (f32(slice) + 0.5) / f32(slices));
    return out;
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    return textureSampleLevel(tSource, sLinear, in.uvw, 0.0);
}
`;

/**
 * Fills the mip levels below level 0 of 2d textures (all array layers, e.g. the faces of cube textures) by linearly
 * downsampling the level above, and of 3d textures, as `generateMipmap` on WebGL; the textures need render attachment
 * usage
 */
export function createMipmapGenerator(device: GPUDevice) {
  const modules: { [k in '2d' | '3d']?: GPUShaderModule } = {};
  let sampler: GPUSampler | undefined;
  const pipelines = new Map<string, GPURenderPipeline>();

  function getPipeline(format: GPUTextureFormat, dimension: '2d' | '3d') {
    const key = `${format} ${dimension}`;
    let pipeline = pipelines.get(key);
    if (!pipeline) {
      const code = dimension === '3d' ? MipmapShader3d : MipmapShader;
      const module = (modules[dimension] ??= device.createShaderModule({ code, label: `mipmap ${dimension}` }));
      pipeline = device.createRenderPipeline({
        layout: 'auto',
        vertex: { module, entryPoint: 'vertexMain' },
        fragment: { module, entryPoint: 'fragmentMain', targets: [{ format }] },
        primitive: { topology: 'triangle-list' },
        label: `mipmap ${key}`,
      });
      pipelines.set(key, pipeline);
    }
    return pipeline;
  }

  function generate3d(encoder: GPUCommandEncoder, texture: GPUTexture, sampler: GPUSampler) {
    const pipeline = getPipeline(texture.format, '3d');
    for (let level = 1; level < texture.mipLevelCount; ++level) {
      const view = (baseMipLevel: number) => texture.createView({ dimension: '3d', baseMipLevel, mipLevelCount: 1 });
      const target = view(level);
      const bindGroup = device.createBindGroup({
        layout: pipeline.getBindGroupLayout(0),
        entries: [
          { binding: 0, resource: sampler },
          { binding: 1, resource: view(level - 1) },
        ],
      });
      const slices = Math.max(1, texture.depthOrArrayLayers >> level);
      for (let depthSlice = 0; depthSlice < slices; ++depthSlice) {
        const pass = encoder.beginRenderPass({
          colorAttachments: [{ view: target, depthSlice, loadOp: 'clear', storeOp: 'store', clearValue: [0, 0, 0, 0] }],
          label: 'mipmap 3d',
        });
        pass.setPipeline(pipeline);
        pass.setBindGroup(0, bindGroup);
        pass.draw(3, 1, 0, depthSlice);
        pass.end();
      }
    }
  }

  return (encoder: GPUCommandEncoder, texture: GPUTexture) => {
    if (texture.mipLevelCount < 2) return;
    sampler ??= device.createSampler({ magFilter: 'linear', minFilter: 'linear', label: 'mipmap' });
    if (texture.dimension === '3d') {
      generate3d(encoder, texture, sampler);
      return;
    }
    const pipeline = getPipeline(texture.format, '2d');
    for (let layer = 0; layer < texture.depthOrArrayLayers; ++layer) {
      for (let level = 1; level < texture.mipLevelCount; ++level) {
        const view = (baseMipLevel: number) =>
          texture.createView({
            dimension: '2d',
            baseMipLevel,
            mipLevelCount: 1,
            baseArrayLayer: layer,
            arrayLayerCount: 1,
          });
        const bindGroup = device.createBindGroup({
          layout: pipeline.getBindGroupLayout(0),
          entries: [
            { binding: 0, resource: sampler },
            { binding: 1, resource: view(level - 1) },
          ],
        });
        const pass = encoder.beginRenderPass({
          colorAttachments: [{ view: view(level), loadOp: 'clear', storeOp: 'store', clearValue: [0, 0, 0, 0] }],
          label: 'mipmap',
        });
        pass.setPipeline(pipeline);
        pass.setBindGroup(0, bindGroup);
        pass.draw(3);
        pass.end();
      }
    }
  };
}

export type MipmapGenerator = ReturnType<typeof createMipmapGenerator>;
