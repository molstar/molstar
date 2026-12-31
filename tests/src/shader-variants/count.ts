/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { isWebGPUContext, type WebGPUContext } from '@molstar/graphics/gl/contexts/webgpu';
import type { WebGLContext } from '@molstar/graphics/gl/webgl/context';
import { uniqueGlsl, uniqueWgsl } from './unique-text.js';

// What a context compiles, told apart by content: a pipeline by its shader text, its binding and vertex layouts, its
// constants and its state (WebGPU), a program by its two texts (WebGL). The backends key what they compile by defines,
// so the same content under two keys is compiled twice and shows here as made more often than there are of it.

/** A pipeline (WebGPU) or program (WebGL) a context compiled */
export interface Compiled {
  readonly name: string;
  /** the render variant (`dRenderVariant`), empty for kernels and full-screen programs */
  readonly variant: string;
  /** equal for the same content */
  readonly key: string;
  /** equal for the same shader text (WebGL: of both stages) */
  readonly text: string;
  /**
   * Compiles the same content on another context of its backend, alone, its text made another by `unique` so that no
   * cache has it: the time in ms, from the text to a pipeline (a program linked)
   */
  readonly again: (graphics: GraphicsContext, unique: number) => Promise<number>;
}

export interface CompiledRecord {
  readonly list: readonly Compiled[];
  readonly stop: () => void;
}

/** Records what `graphics` compiles from now on */
export function recordCompiled(graphics: GraphicsContext): CompiledRecord {
  return isWebGPUContext(graphics) ? recordPipelines(graphics) : recordPrograms(graphics as WebGLContext);
}

/** Short ids of texts, equal for equal texts */
function createIds(prefix: string) {
  const ids = new Map<string, string>();
  return (text: string) => {
    let id = ids.get(text);
    if (id === undefined) ids.set(text, (id = `${prefix}${ids.size}`));
    return id;
  };
}

const omitLabel = (key: string, value: unknown) => (key === 'label' ? undefined : value);

function recordPipelines(graphics: WebGPUContext): CompiledRecord {
  const { device } = graphics;
  const list: Compiled[] = [];
  const textId = createIds('t');
  const contentId = createIds('p');
  const modules = new WeakMap<GPUShaderModule, string>();
  const groupLayouts = new WeakMap<GPUBindGroupLayout, GPUBindGroupLayoutDescriptor>();
  const layouts = new WeakMap<GPUPipelineLayout, GPUBindGroupLayoutDescriptor[]>();
  const {
    createShaderModule,
    createBindGroupLayout,
    createPipelineLayout,
    createRenderPipeline,
    createRenderPipelineAsync,
    createComputePipeline,
    createComputePipelineAsync,
  } = device;

  device.createShaderModule = (d) => {
    const module = createShaderModule.call(device, d);
    modules.set(module, d.code);
    return module;
  };
  device.createBindGroupLayout = (d) => {
    const layout = createBindGroupLayout.call(device, d);
    groupLayouts.set(layout, { entries: [...d.entries] });
    return layout;
  };
  device.createPipelineLayout = (d) => {
    const layout = createPipelineLayout.call(device, d);
    layouts.set(
      layout,
      [...d.bindGroupLayouts].map((g) => (g && groupLayouts.get(g)) ?? { entries: [] }),
    );
    return layout;
  };

  const layoutOf = (layout: GPUPipelineLayout | 'auto') => (layout === 'auto' ? undefined : layouts.get(layout));
  const makeLayout = (d: GPUDevice, groups: GPUBindGroupLayoutDescriptor[] | undefined) =>
    groups ? d.createPipelineLayout({ bindGroupLayouts: groups.map((g) => d.createBindGroupLayout(g)) }) : 'auto';
  /** the time of a compile alone, in ms, from its text on */
  const time = async (
    graphics: GraphicsContext,
    code: string,
    make: (d: GPUDevice, m: GPUShaderModule) => Promise<unknown>,
  ) => {
    const { device } = graphics as WebGPUContext;
    const start = performance.now();
    await make(device, device.createShaderModule({ code }));
    return performance.now() - start;
  };

  const addRender = (d: GPURenderPipelineDescriptor) => {
    const code = modules.get(d.vertex.module) ?? '';
    const groups = layoutOf(d.layout);
    const text = textId(code);
    const { module: _v, ...vertex } = d.vertex;
    const { module: _f, ...fragment } = d.fragment ?? { module: undefined };
    const state = { vertex, fragment, primitive: d.primitive, depthStencil: d.depthStencil };
    // `<program> <variant> <state>|<target>|<draw mode>`, a program's name may hold spaces
    const [, name, variant] = /^(.*) (\S*) \S+$/.exec((d.label ?? '').replace(/\|.*$/, '')) ?? [];
    list.push({
      name: name ?? d.label ?? '',
      variant: variant ?? '',
      text,
      key: contentId(JSON.stringify([text, groups, state], omitLabel)),
      again: (graphics, unique) =>
        time(graphics, uniqueWgsl(code, unique), (device, module) =>
          device.createRenderPipelineAsync({
            ...state,
            layout: makeLayout(device, groups),
            vertex: { ...vertex, module },
            fragment: d.fragment ? { ...d.fragment, module } : undefined,
          }),
        ),
    });
  };
  const addCompute = (d: GPUComputePipelineDescriptor) => {
    const code = modules.get(d.compute.module) ?? '';
    const groups = layoutOf(d.layout);
    const text = textId(code);
    const { module: _, ...compute } = d.compute;
    list.push({
      name: d.label ?? '',
      variant: '',
      text,
      key: contentId(JSON.stringify([text, groups, compute], omitLabel)),
      again: (graphics, unique) =>
        time(graphics, uniqueWgsl(code, unique), (device, module) =>
          device.createComputePipelineAsync({ layout: makeLayout(device, groups), compute: { ...compute, module } }),
        ),
    });
  };

  device.createRenderPipeline = (d) => (addRender(d), createRenderPipeline.call(device, d));
  device.createRenderPipelineAsync = (d) => (addRender(d), createRenderPipelineAsync.call(device, d));
  device.createComputePipeline = (d) => (addCompute(d), createComputePipeline.call(device, d));
  device.createComputePipelineAsync = (d) => (addCompute(d), createComputePipelineAsync.call(device, d));
  return {
    list,
    stop: () =>
      Object.assign(device, {
        createShaderModule,
        createBindGroupLayout,
        createPipelineLayout,
        createRenderPipeline,
        createRenderPipelineAsync,
        createComputePipeline,
        createComputePipelineAsync,
      }),
  };
}

function recordPrograms(graphics: WebGLContext): CompiledRecord {
  const { gl, resources } = graphics;
  const list: Compiled[] = [];
  const textId = createIds('t');
  const contentId = createIds('p');
  const sources = new WeakMap<WebGLShader, string>();
  const attached = new WeakMap<WebGLProgram, WebGLShader[]>();
  const locations = new WeakMap<WebGLProgram, [number, string][]>();
  const { shaderSource, attachShader, bindAttribLocation, linkProgram } = gl;
  const { program } = resources;
  /** of the program linking: its shader code's extensions are read for its texts, just before they are compiled */
  let linking = { name: '', variant: '' };

  resources.program = (defineValues, shaderCode, schema) => {
    const asked = { name: shaderCode.name, variant: String(defineValues.dRenderVariant?.ref.value ?? '') };
    const { extensions } = shaderCode;
    const watched = {
      ...shaderCode,
      get extensions() {
        linking = asked;
        return extensions;
      },
    };
    return program(defineValues, watched, schema);
  };
  gl.shaderSource = (shader, source) => {
    sources.set(shader, source);
    shaderSource.call(gl, shader, source);
  };
  gl.attachShader = (p, shader) => {
    attached.set(p, [...(attached.get(p) ?? []), shader]);
    attachShader.call(gl, p, shader);
  };
  gl.bindAttribLocation = (p, index, name) => {
    locations.set(p, [...(locations.get(p) ?? []), [index, name]]);
    bindAttribLocation.call(gl, p, index, name);
  };
  gl.linkProgram = (p) => {
    linkProgram.call(gl, p);
    const shaders = attached.get(p) ?? [];
    const sourceOf = (type: number) =>
      sources.get(shaders.find((s) => gl.getShaderParameter(s, gl.SHADER_TYPE) === type) ?? {}) ?? '';
    const vert = sourceOf(gl.VERTEX_SHADER);
    const frag = sourceOf(gl.FRAGMENT_SHADER);
    const attributes = locations.get(p) ?? [];
    const text = textId(`${vert}\n${frag}`);
    list.push({
      ...linking,
      text,
      key: contentId(JSON.stringify([text, attributes])),
      again: async (graphics, unique) => {
        const { gl } = graphics as WebGLContext;
        const start = performance.now();
        const again = gl.createProgram()!;
        const compiled = [
          [gl.VERTEX_SHADER, vert] as const,
          [gl.FRAGMENT_SHADER, uniqueGlsl(frag, unique)] as const,
        ].map(([type, source]) => {
          const shader = gl.createShader(type)!;
          gl.shaderSource(shader, source);
          gl.compileShader(shader);
          gl.attachShader(again, shader);
          return shader;
        });
        for (const [index, name] of attributes) gl.bindAttribLocation(again, index, name);
        gl.linkProgram(again);
        // waits for the link
        if (!gl.getProgramParameter(again, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(again) ?? 'link');
        const time = performance.now() - start;
        for (const shader of compiled) gl.deleteShader(shader);
        gl.deleteProgram(again);
        return time;
      },
    });
  };
  return {
    list,
    stop: () => {
      resources.program = program;
      Object.assign(gl, { shaderSource, attachShader, bindAttribLocation, linkProgram });
    },
  };
}
