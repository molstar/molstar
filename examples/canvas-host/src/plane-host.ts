/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Canvas3DComposition, CompositionLayerDraw } from '@molstar/graphics/canvas3d/composition';

/**
 * A host renderer that knows WebGL or WebGPU and nothing of Mol*: it draws a quad of four corners in one colour
 * through a matrix, with what a layer's callback hands it alone (`CompositionLayerDraw`). Depth-tested with Mol*'s
 * reversed depth (`GREATER`), written where the target allows it
 */
export interface PlaneHost {
  quad(draw: CompositionLayerDraw, corners: readonly (readonly number[])[], color: readonly number[]): void;
  /** a frame begins: the WebGPU uniforms of the last one reused */
  newFrame(): void;
}

export function createPlaneHost(raw: Canvas3DComposition['raw']): PlaneHost {
  return raw.backend === 'webgl' ? createWebGLHost(raw.gl) : createWebGPUHost(raw.device);
}

/** the corners as two triangles */
const Order = [0, 1, 2, 0, 2, 3];

function createWebGLHost(gl: WebGLRenderingContext | WebGL2RenderingContext): PlaneHost {
  const shader = (type: number, source: string) => {
    const s = gl.createShader(type)!;
    gl.shaderSource(s, source);
    gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s) ?? 'shader');
    return s;
  };
  // GLSL ES 1.0: WebGL1 and WebGL2 alike
  const program = gl.createProgram()!;
  const vertex =
    'attribute vec3 aPosition; uniform mat4 uMatrix; void main() { gl_Position = uMatrix * vec4(aPosition, 1.0); }';
  const fragment = 'precision mediump float; uniform vec4 uColor; void main() { gl_FragColor = uColor; }';
  gl.attachShader(program, shader(gl.VERTEX_SHADER, vertex));
  gl.attachShader(program, shader(gl.FRAGMENT_SHADER, fragment));
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program) ?? 'program');
  const aPosition = gl.getAttribLocation(program, 'aPosition');
  const uMatrix = gl.getUniformLocation(program, 'uMatrix');
  const uColor = gl.getUniformLocation(program, 'uColor');
  const buffer = gl.createBuffer();

  return {
    quad(draw, corners, color) {
      const t = draw.target;
      if (t.backend !== 'webgl') throw new Error('expected WebGL');
      // handed over bound to the target, viewport set, no program, the tests off (`WebGLHostDrawTarget`)
      gl.useProgram(program);
      gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
      gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(Order.flatMap((i) => corners[i].slice(0, 3))), gl.STREAM_DRAW);
      gl.enableVertexAttribArray(aPosition);
      gl.vertexAttribPointer(aPosition, 3, gl.FLOAT, false, 0, 0);
      gl.uniformMatrix4fv(uMatrix, false, draw.camera.projectionView);
      gl.uniform4fv(uColor, color as number[]);
      if (t.depth !== 'none') {
        gl.enable(gl.DEPTH_TEST);
        gl.depthFunc(gl.GREATER);
        gl.depthMask(t.depth === 'read-write');
      }
      gl.drawArrays(gl.TRIANGLES, 0, 6);
      // what the host changed needs no undoing: Mol* forgets its cached state after a layer's callback
    },
    newFrame() {},
  };
}

/** `GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST` (the DOM types declare WebGPU's interfaces, not its constants) */
const UniformUsage = 0x40 | 0x08;

const PlaneWgsl = /* wgsl */ `
struct Quad {
    m: mat4x4<f32>,
    color: vec4<f32>,
    corners: array<vec4<f32>, 4>,
};
@group(0) @binding(0) var<uniform> quad: Quad;

@vertex
fn vertexMain(@builtin(vertex_index) i: u32) -> @builtin(position) vec4<f32> {
    var order = array<u32, 6>(0u, 1u, 2u, 0u, 2u, 3u);
    return quad.m * vec4<f32>(quad.corners[order[i]].xyz, 1.0);
}

@fragment
fn fragmentMain() -> @location(0) vec4<f32> {
    return quad.color;
}
`;

function createWebGPUHost(device: GPUDevice): PlaneHost {
  const module = device.createShaderModule({ code: PlaneWgsl });
  const pipelines = new Map<string, GPURenderPipeline>();
  type Target = Extract<CompositionLayerDraw['target'], { backend: 'webgpu' }>;
  const getPipeline = (t: Target) => {
    const key = `${t.colorFormat}|${t.depthFormat}|${t.depth}`;
    let pipeline = pipelines.get(key);
    if (!pipeline) {
      pipeline = device.createRenderPipeline({
        layout: 'auto',
        vertex: { module, entryPoint: 'vertexMain' },
        fragment: { module, entryPoint: 'fragmentMain', targets: [{ format: t.colorFormat }] },
        depthStencil: t.depthFormat
          ? { format: t.depthFormat, depthWriteEnabled: t.depth === 'read-write', depthCompare: 'greater' }
          : undefined,
      });
      pipelines.set(key, pipeline);
    }
    return pipeline;
  };
  // a uniform buffer a draw of an encoder: a layer is called once a sample (and an eye) on one encoder, and a queue
  // write lands before the encoder's commands, so one buffer would hold the last sample's camera for all of them. Used
  // again from the next encoder (a write after a submit lands after what it submitted): an image pass, which has no
  // `frameStarted`, submits its samples on encoders of their own
  const uniforms: GPUBuffer[] = [];
  let used = 0;
  let encoder: GPUCommandEncoder | undefined;
  const data = new Float32Array(16 + 4 + 16);

  return {
    quad(draw, corners, color) {
      const t = draw.target;
      if (t.backend !== 'webgpu') throw new Error('expected WebGPU');
      if (t.encoder !== encoder) {
        encoder = t.encoder;
        used = 0;
      }
      data.set(draw.camera.projectionView, 0);
      data.set(color, 16);
      for (let i = 0; i < 4; ++i) data.set([corners[i][0], corners[i][1], corners[i][2], 1], 20 + i * 4);
      if (used === uniforms.length) {
        uniforms.push(device.createBuffer({ size: data.byteLength, usage: UniformUsage }));
      }
      const buffer = uniforms[used++];
      device.queue.writeBuffer(buffer, 0, data);
      const pipeline = getPipeline(t);
      const bindGroup = device.createBindGroup({
        layout: pipeline.getBindGroupLayout(0),
        entries: [{ binding: 0, resource: { buffer } }],
      });
      // a pass of the host's own on the frame's encoder, loading what is there (`WebGPUHostDrawTarget`)
      const stencil = !!t.depthFormat?.includes('stencil');
      const pass = t.encoder.beginRenderPass({
        colorAttachments: [{ view: t.colorView, loadOp: 'load', storeOp: 'store' }],
        depthStencilAttachment: t.depthView
          ? t.depth === 'read-only'
            ? { view: t.depthView, depthReadOnly: true, stencilReadOnly: stencil || undefined }
            : {
                view: t.depthView,
                depthLoadOp: 'load',
                depthStoreOp: 'store',
                ...(stencil ? { stencilLoadOp: 'load' as const, stencilStoreOp: 'store' as const } : {}),
              }
          : undefined,
      });
      const v = t.viewport;
      pass.setViewport(v.x, v.y, v.width, v.height, 0, 1);
      pass.setPipeline(pipeline);
      pass.setBindGroup(0, bindGroup);
      pass.draw(6);
      pass.end();
    },
    newFrame() {
      used = 0;
    },
  };
}
