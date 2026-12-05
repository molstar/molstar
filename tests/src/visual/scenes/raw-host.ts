/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Canvas3DComposition, CompositionLayerDraw } from '@molstar/graphics/canvas3d/composition';

/**
 * A host renderer knowing WebGL or WebGPU and nothing of Mol*: what the composition interface hands it is all it uses
 * (`Canvas3DComposition`). Quads of four corners through a matrix in one colour, depth-tested (`GREATER`, Mol*'s
 * reversed depth) where `test` and the target has depth, written where the target allows
 */
export interface RawHost {
  quad(
    draw: CompositionLayerDraw,
    matrix: Float32Array,
    corners: readonly number[][],
    color: readonly number[],
    test?: boolean,
  ): void;
  /**
   * Checks the hand-over state against the documented one (`WebGLHostDrawTarget`), then leaves the GL state changed
   * everywhere Mol* caches it (WebGPU: an empty pass on the encoder); returns the state errors
   */
  trash(draw: CompositionLayerDraw): string[];
}

export function createRawHost(raw: Canvas3DComposition['raw']): RawHost {
  return raw.backend === 'webgl' ? createWebGLHost(raw.gl) : createWebGPUHost(raw.device);
}

function createWebGLHost(gl: WebGLRenderingContext | WebGL2RenderingContext): RawHost {
  const isWebGL2 = typeof WebGL2RenderingContext !== 'undefined' && gl instanceof WebGL2RenderingContext;
  const shader = (type: number, source: string) => {
    const s = gl.createShader(type)!;
    gl.shaderSource(s, source);
    gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s) ?? 'shader');
    return s;
  };
  const program = gl.createProgram()!;
  gl.attachShader(
    program,
    shader(
      gl.VERTEX_SHADER,
      'attribute vec3 aPosition; uniform mat4 uMatrix; void main() { gl_Position = uMatrix * vec4(aPosition, 1.0); }',
    ),
  );
  gl.attachShader(
    program,
    shader(gl.FRAGMENT_SHADER, 'precision mediump float; uniform vec4 uColor; void main() { gl_FragColor = uColor; }'),
  );
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program) ?? 'program');
  const aPosition = gl.getAttribLocation(program, 'aPosition');
  const uMatrix = gl.getUniformLocation(program, 'uMatrix');
  const uColor = gl.getUniformLocation(program, 'uColor');
  const buffer = gl.createBuffer();
  const junk = gl.createTexture();
  gl.bindTexture(gl.TEXTURE_2D, junk);
  gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 1, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array([255, 0, 255, 255]));
  // a buffer bound to the element array is not bound to another target (WebGL)
  const junkElements = gl.createBuffer();
  const junkArray = gl.createBuffer();
  const junkUniforms = gl.createBuffer();
  if (isWebGL2) {
    const gl2 = gl as WebGL2RenderingContext;
    gl2.bindBuffer(gl2.UNIFORM_BUFFER, junkUniforms);
    gl2.bufferData(gl2.UNIFORM_BUFFER, 1024, gl2.STATIC_DRAW);
  }
  const vao = isWebGL2 ? (gl as WebGL2RenderingContext).createVertexArray() : null;
  // what Mol* never sets but depends on (`WebGLState.restoreUnowned`): a sampler overriding texture filtering, a
  // buffer bound for pixel unpacking
  const junkSampler = isWebGL2 ? (gl as WebGL2RenderingContext).createSampler() : null;
  const junkPixels = isWebGL2 ? gl.createBuffer() : null;
  if (isWebGL2) {
    const gl2 = gl as WebGL2RenderingContext;
    gl2.samplerParameteri(junkSampler!, gl2.TEXTURE_MIN_FILTER, gl2.NEAREST);
    gl2.samplerParameteri(junkSampler!, gl2.TEXTURE_MAG_FILTER, gl2.NEAREST);
    gl2.samplerParameteri(junkSampler!, gl2.TEXTURE_WRAP_S, gl2.REPEAT);
    gl2.samplerParameteri(junkSampler!, gl2.TEXTURE_WRAP_T, gl2.REPEAT);
  }

  return {
    quad(draw, matrix, corners, color, test = true) {
      const t = draw.target;
      if (t.backend !== 'webgl') throw new Error('expected WebGL');
      const order = [0, 1, 2, 0, 2, 3];
      gl.useProgram(program);
      gl.bindBuffer(gl.ARRAY_BUFFER, buffer);
      gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(order.flatMap((i) => corners[i].slice(0, 3))), gl.STREAM_DRAW);
      gl.enableVertexAttribArray(aPosition);
      gl.vertexAttribPointer(aPosition, 3, gl.FLOAT, false, 0, 0);
      gl.uniformMatrix4fv(uMatrix, false, matrix);
      gl.uniform4fv(uColor, color as number[]);
      if (test && t.depth !== 'none') {
        gl.enable(gl.DEPTH_TEST);
        gl.depthFunc(gl.GREATER);
        gl.depthMask(t.depth === 'read-write');
      } else {
        gl.disable(gl.DEPTH_TEST);
      }
      gl.drawArrays(gl.TRIANGLES, 0, 6);
    },
    trash(draw) {
      const t = draw.target;
      if (t.backend !== 'webgl') throw new Error('expected WebGL');
      const errors: string[] = [];
      const expect = (name: string, actual: unknown, expected: unknown) => {
        if (JSON.stringify(actual) !== JSON.stringify(expected)) {
          errors.push(`${draw.point}: ${name} ${JSON.stringify(actual)}, expected ${JSON.stringify(expected)}`);
        }
      };
      expect('program', gl.getParameter(gl.CURRENT_PROGRAM), null);
      if (isWebGL2) expect('vertex array', gl.getParameter((gl as WebGL2RenderingContext).VERTEX_ARRAY_BINDING), null);
      expect('framebuffer', gl.getParameter(gl.FRAMEBUFFER_BINDING) === t.framebuffer, true);
      const v = t.viewport;
      expect('viewport', Array.from(gl.getParameter(gl.VIEWPORT) as Int32Array), [v.x, v.y, v.width, v.height]);
      for (const [name, cap] of [
        ['blend', gl.BLEND],
        ['depth test', gl.DEPTH_TEST],
        ['stencil test', gl.STENCIL_TEST],
        ['cull face', gl.CULL_FACE],
        ['scissor test', gl.SCISSOR_TEST],
      ] as const) {
        expect(name, gl.isEnabled(cap), false);
      }
      expect('color mask', gl.getParameter(gl.COLOR_WRITEMASK), [true, true, true, true]);
      expect('depth mask', gl.getParameter(gl.DEPTH_WRITEMASK), t.depth === 'read-write');
      // what Mol* never sets, at GL's defaults again (`WebGLState.restoreUnowned`: before its passes after a host's
      // calls; a frame drawn with them changed would not show it, a discard drawing nothing over the last image)
      for (const [name, cap, on] of [
        ['polygon offset fill', gl.POLYGON_OFFSET_FILL, false],
        ['sample coverage', gl.SAMPLE_COVERAGE, false],
        ['alpha to coverage', gl.SAMPLE_ALPHA_TO_COVERAGE, false],
        ['dither', gl.DITHER, true],
      ] as const) {
        expect(name, gl.isEnabled(cap), on);
      }
      expect('depth range', Array.from(gl.getParameter(gl.DEPTH_RANGE) as Float32Array), [0, 1]);
      expect('pack alignment', gl.getParameter(gl.PACK_ALIGNMENT), 4);
      if (isWebGL2) {
        const gl2 = gl as WebGL2RenderingContext;
        expect('rasterizer discard', gl2.isEnabled(gl2.RASTERIZER_DISCARD), false);
        for (const [name, p] of [
          ['unpack row length', gl2.UNPACK_ROW_LENGTH],
          ['unpack skip rows', gl2.UNPACK_SKIP_ROWS],
          ['pack row length', gl2.PACK_ROW_LENGTH],
          ['pack skip pixels', gl2.PACK_SKIP_PIXELS],
        ] as const) {
          expect(name, gl2.getParameter(p), 0);
        }
        expect('pixel unpack buffer', gl2.getParameter(gl2.PIXEL_UNPACK_BUFFER_BINDING), null);
        const active = gl2.getParameter(gl2.ACTIVE_TEXTURE);
        gl2.activeTexture(gl2.TEXTURE0);
        expect('sampler of unit 0', gl2.getParameter(gl2.SAMPLER_BINDING), null);
        gl2.activeTexture(active);
      }

      // everything Mol* caches, changed
      gl.useProgram(program);
      if (vao) (gl as WebGL2RenderingContext).bindVertexArray(vao);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, junkElements);
      gl.bindBuffer(gl.ARRAY_BUFFER, junkArray);
      for (let unit = 0; unit < 8; ++unit) {
        gl.activeTexture(gl.TEXTURE0 + unit);
        gl.bindTexture(gl.TEXTURE_2D, junk);
      }
      gl.activeTexture(gl.TEXTURE3);
      if (isWebGL2) {
        const gl2 = gl as WebGL2RenderingContext;
        for (let i = 0; i < 4; ++i) gl2.bindBufferBase(gl2.UNIFORM_BUFFER, i, junkUniforms);
      }
      gl.enable(gl.BLEND);
      gl.blendFuncSeparate(gl.ZERO, gl.ONE, gl.ONE, gl.ZERO);
      gl.blendEquation(gl.FUNC_SUBTRACT);
      gl.blendColor(0.3, 0.2, 0.1, 0.5);
      gl.colorMask(false, true, false, true);
      gl.enable(gl.DEPTH_TEST);
      gl.depthFunc(gl.NEVER);
      gl.depthMask(false);
      gl.clearDepth(0.5);
      gl.clearColor(1, 0, 1, 1);
      gl.enable(gl.STENCIL_TEST);
      gl.stencilFunc(gl.NEVER, 3, 0x0f);
      gl.stencilOp(gl.INCR, gl.DECR, gl.INVERT);
      gl.stencilMask(0x0f);
      gl.clearStencil(7);
      gl.enable(gl.CULL_FACE);
      gl.cullFace(gl.FRONT_AND_BACK);
      gl.frontFace(gl.CW);
      gl.enable(gl.SCISSOR_TEST);
      gl.scissor(0, 0, 1, 1);
      gl.viewport(0, 0, 1, 1);

      // and what Mol* never sets but depends on, changed (`WebGLState.restoreUnowned` puts it back)
      gl.enable(gl.POLYGON_OFFSET_FILL);
      gl.polygonOffset(4, 4);
      gl.enable(gl.SAMPLE_COVERAGE);
      gl.sampleCoverage(0.5, true);
      gl.enable(gl.SAMPLE_ALPHA_TO_COVERAGE);
      gl.disable(gl.DITHER);
      gl.depthRange(0.25, 0.75);
      gl.pixelStorei(gl.PACK_ALIGNMENT, 8);
      if (isWebGL2) {
        const gl2 = gl as WebGL2RenderingContext;
        gl2.enable(gl2.RASTERIZER_DISCARD);
        gl2.pixelStorei(gl2.UNPACK_ROW_LENGTH, 7);
        gl2.pixelStorei(gl2.UNPACK_SKIP_ROWS, 1);
        gl2.pixelStorei(gl2.PACK_ROW_LENGTH, 7);
        gl2.pixelStorei(gl2.PACK_SKIP_PIXELS, 1);
        gl2.bindBuffer(gl2.PIXEL_UNPACK_BUFFER, junkPixels);
        for (let unit = 0; unit < 8; ++unit) gl2.bindSampler(unit, junkSampler);
      }
      return errors;
    },
  };
}

const HostWgsl = /* wgsl */ `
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

function createWebGPUHost(device: GPUDevice): RawHost {
  const module = device.createShaderModule({ code: HostWgsl });
  const pipelines = new Map<string, GPURenderPipeline>();
  type Target = Extract<CompositionLayerDraw['target'], { backend: 'webgpu' }>;
  const getPipeline = (t: Target, test: boolean) => {
    const write = test && t.depth === 'read-write';
    const key = `${t.colorFormat}|${t.depthFormat}|${test}|${write}`;
    let pipeline = pipelines.get(key);
    if (!pipeline) {
      pipeline = device.createRenderPipeline({
        layout: 'auto',
        vertex: { module, entryPoint: 'vertexMain' },
        fragment: { module, entryPoint: 'fragmentMain', targets: [{ format: t.colorFormat }] },
        depthStencil: t.depthFormat
          ? { format: t.depthFormat, depthWriteEnabled: write, depthCompare: test ? 'greater' : 'always' }
          : undefined,
      });
      pipelines.set(key, pipeline);
    }
    return pipeline;
  };
  const beginPass = (t: Target) => {
    const stencil = !!t.depthFormat?.includes('stencil');
    return t.encoder.beginRenderPass({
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
  };
  return {
    quad(draw, matrix, corners, color, test = true) {
      const t = draw.target;
      if (t.backend !== 'webgpu') throw new Error('expected WebGPU');
      const data = new Float32Array(16 + 4 + 16);
      data.set(matrix, 0);
      data.set(color, 16);
      for (let i = 0; i < 4; ++i) data.set([...corners[i].slice(0, 3), 1], 20 + i * 4);
      const buffer = device.createBuffer({
        size: data.byteLength,
        // `GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST` (the tests' types declare no globals)
        usage: 0x40 | 0x08,
      });
      device.queue.writeBuffer(buffer, 0, data);
      const pipeline = getPipeline(t, test && !!t.depthView);
      const bindGroup = device.createBindGroup({
        layout: pipeline.getBindGroupLayout(0),
        entries: [{ binding: 0, resource: { buffer } }],
      });
      const pass = beginPass(t);
      const v = t.viewport;
      pass.setViewport(v.x, v.y, v.width, v.height, 0, 1);
      pass.setPipeline(pipeline);
      pass.setBindGroup(0, bindGroup);
      pass.draw(6);
      pass.end();
    },
    trash(draw) {
      const t = draw.target;
      if (t.backend !== 'webgpu') throw new Error('expected WebGPU');
      // no state is shared: a pass of the host's own, drawing nothing
      const pass = beginPass(t);
      pass.setViewport(0, 0, 1, 1, 0, 1);
      pass.end();
      return [];
    },
  };
}

/** a square of half size `h` about `center` facing the camera of `view` (column-major) */
export function facingSquare(center: readonly number[], view: ArrayLike<number>, h: number) {
  const right = [view[0], view[4], view[8]];
  const up = [view[1], view[5], view[9]];
  const at = (a: number, b: number) => center.map((c, i) => c + a * h * right[i] + b * h * up[i]);
  return [at(-1, -1), at(1, -1), at(1, 1), at(-1, 1)];
}
