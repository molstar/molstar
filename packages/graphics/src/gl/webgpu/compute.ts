/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { isTimingMode } from '@molstar/core/util/debug';
import { now } from '@molstar/core/util/now';
import { idFactory } from '@molstar/core/util/id-factory';
import {
  type ComputeContext,
  type ComputeKernel,
  type KernelCode,
  type KernelRequest,
  type KernelSchema,
  type KernelValues,
  type StorageBuffer,
  type StorageTextureAccess,
  StorageViewAlignment,
  type TransientRange,
} from '../compute.js';
import { ValueCell } from '@molstar/core/util';
import { Compile, type CompileJob } from '../compile-job.js';
import type { PendingWork } from '../pending-work.js';
import {
  type DefineLookup,
  getTextureDimension,
  type RenderableSchema,
  type TextureSpec,
} from '../renderable/schema.js';
import type { DefineType, DefineValues } from '../shader-code.js';
import { preprocessShader } from '../shader-preprocessor.js';
import type { GraphicsStats } from '../stats.js';
import type { TextureKind } from '../texture.js';
import type { UniformsList } from '../uniform.js';
import { createUniformBlockData, createUniformBlockWriter, getUniformBlockLayout } from '../uniform-layout.js';
import { BufferUsage, MapMode, ShaderStage } from './constants.js';
import { getOverrideConstants, getWgslDefineLookup, getWgslDefines } from './program.js';
import { getWgslKernel } from './shader/kernels.js';
import { asWebGPUTexture, getGPUTextureFormat, type Release, type WebGPUByteCounts } from './texture.js';
import { getWgslType } from './uniform-declarations.js';
import { createUniformSnapshot, type UniformRing } from './uniform-ring.js';
import { getWgslTextureType } from './wgsl-declarations.js';

/** What the compute context needs of the WebGPU context */
export interface WebGPUComputeEnv {
  readonly device: GPUDevice;
  readonly ring: UniformRing;
  readonly stats: GraphicsStats;
  readonly pending: PendingWork;
  /** what `GraphicsResources.collectCompiles` collects, while its plan runs */
  readonly getCollecting: () => CompileJob[] | undefined;
  release: Release;
  /** Records commands outside of passes (ends the open pass encoder) */
  encode: (commands: (encoder: GPUCommandEncoder) => void) => void;
  /** Submits the recorded commands */
  flush: () => void;
  /** Runs `work` once the commands recorded so far are submitted (after a caller's submit, `FrameScopeOptions`) */
  afterSubmit: (work: () => void) => void;
  /** The submissions so far: the transient ranges (`writeTransient`) reused from the next one on */
  getSubmitCount: () => number;
  /** The encoder of the open compute pass, begun on first use */
  getComputePassEncoder: () => GPUComputePassEncoder;
  beginComputePass: (options: { label: string }) => void;
  endComputePass: () => void;
  onError: (message: string) => void;
  /** bytes of the storage buffers created and not destroyed yet */
  storageBufferBytes: number;
  /** bytes of the other live resources, here the staging buffers of reads (`pixelPack`) */
  readonly byteCounts: WebGPUByteCounts;
}

const getNextStorageBufferId = idFactory();
const getNextKernelPipelineId = idFactory();

/**
 * Storage buffers can also be copied, cleared, read back, used for indirect dispatches and draws, and bound as vertex
 * buffers (instanced attributes written by kernels, GPU culling)
 */
const StorageBufferUsage =
  BufferUsage.STORAGE |
  BufferUsage.COPY_SRC |
  BufferUsage.COPY_DST |
  BufferUsage.INDIRECT |
  BufferUsage.VERTEX |
  BufferUsage.INDEX;

export interface WebGPUStorageBuffer extends StorageBuffer {
  getGPUBuffer: () => GPUBuffer;
  /** what a bind group binds of it: one object as long as that is the same (compared, and a key, for bind groups) */
  readonly binding: GPUBufferBinding;
  /** bumped when the GPU buffer is recreated (device loss) */
  readonly version: number;
}

const StorageBuffers = new WeakSet<StorageBuffer>();

export function isWebGPUStorageBuffer(x: unknown): x is WebGPUStorageBuffer {
  return StorageBuffers.has(x as StorageBuffer);
}

export function asWebGPUStorageBuffer(buffer: StorageBuffer): WebGPUStorageBuffer {
  if (!StorageBuffers.has(buffer)) throw new Error('expected a WebGPU storage buffer');
  return buffer as WebGPUStorageBuffer;
}

function createStorageBuffer(env: WebGPUComputeEnv, byteLength: number, label?: string): WebGPUStorageBuffer {
  if (byteLength <= 0 || byteLength % 4 !== 0) {
    throw new Error(`storage buffer size must be a positive multiple of 4, got ${byteLength}`);
  }
  const create = () => env.device.createBuffer({ size: byteLength, usage: StorageBufferUsage, label });
  const gpuBuffer = create();
  const binding: GPUBufferBinding = { buffer: gpuBuffer };
  const version = 0;
  let destroyed = false;
  env.stats.resourceCounts.storageBuffer += 1;
  env.storageBufferBytes += byteLength;

  const range = (byteOffset = 0, length = byteLength - byteOffset) => {
    if (byteOffset < 0 || length < 0 || byteOffset + length > byteLength || byteOffset % 4 || length % 4) {
      throw new Error(`invalid storage buffer range ${byteOffset}, ${length} of ${byteLength} bytes`);
    }
    return length;
  };

  const buffer: WebGPUStorageBuffer = {
    id: getNextStorageBufferId(),
    label,
    byteLength,
    get version() {
      return version;
    },
    getGPUBuffer: () => gpuBuffer,
    binding,
    write: (data, byteOffset = 0) => {
      range(byteOffset, data.byteLength);
      env.device.queue.writeBuffer(gpuBuffer, byteOffset, data.buffer, data.byteOffset, data.byteLength);
    },
    clear: (byteOffset = 0, length?: number) => {
      const size = range(byteOffset, length);
      env.encode((encoder) => encoder.clearBuffer(gpuBuffer, byteOffset, size));
    },
    copyTo: (target, srcByteOffset = 0, dstByteOffset = 0, length?: number) => {
      const size = range(
        srcByteOffset,
        length ?? Math.min(byteLength - srcByteOffset, target.byteLength - dstByteOffset),
      );
      const { buffer: dst, offset = 0 } = asWebGPUStorageBuffer(target).binding;
      env.encode((encoder) => encoder.copyBufferToBuffer(gpuBuffer, srcByteOffset, dst, offset + dstByteOffset, size));
    },
    readAsync: (byteOffset = 0, length?: number, quiet?: boolean) => {
      const size = range(byteOffset, length);
      const { device } = env;
      const staging = device.createBuffer({ size, usage: BufferUsage.MAP_READ | BufferUsage.COPY_DST });
      env.byteCounts.pixelPack += size;
      env.stats.resourceCounts.pixelPack += 1;
      env.encode((encoder) => encoder.copyBufferToBuffer(gpuBuffer, byteOffset, staging, 0, size));
      // a buffer can only be mapped once the commands using it are submitted
      env.flush();
      const read = new Promise<void>((resolve, reject) => {
        env.afterSubmit(() => staging.mapAsync(MapMode.READ).then(resolve, reject));
      })
        .then(() => {
          const out = staging.getMappedRange().slice(0);
          staging.unmap();
          return out;
        })
        .finally(() => {
          staging.destroy();
          env.byteCounts.pixelPack -= size;
          env.stats.resourceCounts.pixelPack -= 1;
        });
      return env.pending.track(read, 'storage buffer read', { quiet });
    },
    getByteCount: () => byteLength,
    get isDestroyed() {
      return destroyed;
    },
    destroy: () => {
      if (destroyed) return;
      destroyed = true;
      env.release(gpuBuffer);
      env.stats.resourceCounts.storageBuffer -= 1;
      env.storageBufferBytes -= byteLength;
    },
  };
  StorageBuffers.add(buffer);
  return buffer;
}

/** `ComputeContext.createBufferView` */
function createStorageBufferView(source: WebGPUStorageBuffer, offset: number): WebGPUStorageBuffer {
  const byteLength = source.byteLength - offset;
  if (offset < 0 || offset % StorageViewAlignment !== 0 || byteLength <= 0) {
    throw new Error(`invalid view of a storage buffer at ${offset} of ${source.byteLength} bytes`);
  }
  const view: WebGPUStorageBuffer = {
    id: getNextStorageBufferId(),
    label: source.label,
    byteLength,
    get version() {
      return source.version;
    },
    getGPUBuffer: source.getGPUBuffer,
    binding: { ...source.binding, offset: (source.binding.offset ?? 0) + offset, size: byteLength },
    write: (data, byteOffset = 0) => source.write(data, offset + byteOffset),
    clear: (byteOffset = 0, length = byteLength - byteOffset) => source.clear(offset + byteOffset, length),
    copyTo: (target, srcByteOffset = 0, dstByteOffset = 0, length?: number) =>
      source.copyTo(target, offset + srcByteOffset, dstByteOffset, length),
    readAsync: (byteOffset = 0, length = byteLength - byteOffset, quiet?: boolean) =>
      source.readAsync(offset + byteOffset, length, quiet),
    // counted with the source
    getByteCount: () => 0,
    get isDestroyed() {
      return source.isDestroyed;
    },
    destroy: () => {},
  };
  StorageBuffers.add(view);
  return view;
}

const BufferViews = new WeakMap<GPUBuffer, WebGPUStorageBuffer>();

/**
 * A buffer of the renderer (a data page) as a storage buffer kernels bind read-only, the same view per buffer (stable
 * bind groups); owned by the renderer: writes, copies, reads and `destroy` are not the kernels' to do
 */
export function getStorageBufferView(buffer: GPUBuffer): WebGPUStorageBuffer {
  let view = BufferViews.get(buffer);
  if (view) return view;
  const notOwned = () => {
    throw new Error(`'${buffer.label}' is a view of a buffer of the renderer`);
  };
  view = {
    id: getNextStorageBufferId(),
    byteLength: buffer.size,
    version: 0,
    getGPUBuffer: () => buffer,
    binding: { buffer },
    write: notOwned,
    clear: notOwned,
    copyTo: notOwned,
    readAsync: notOwned,
    // counted with the render items
    getByteCount: () => 0,
    isDestroyed: false,
    destroy: () => {},
  };
  StorageBuffers.add(view);
  BufferViews.set(buffer, view);
  return view;
}

//

type KernelBinding =
  | { kind: 'uniforms'; binding: number }
  | { kind: 'sampler'; binding: number }
  | { kind: 'storage-buffer'; name: string; binding: number; readOnly: boolean }
  | { kind: 'texture'; name: string; binding: number; spec: TextureSpec<TextureKind> }
  | {
      kind: 'storage-texture';
      name: string;
      binding: number;
      format: GPUTextureFormat;
      access: GPUStorageTextureAccess;
      dimension: '2d' | '3d';
    };

/**
 * Whether a kernel samples `spec` filtered (`textureSampleLevel` with `sLinear`), not only by `textureLoad`: a linear
 * texture of a format every device filters (not 32-bit floats, which need `float32-filterable`)
 */
function isFilteredTexture(spec: TextureSpec<TextureKind>) {
  return spec.filter === 'linear' && spec.sampleType === 'float' && spec.dataType !== 'float';
}

/**
 * Bindings of a kernel schema in group 0: the uniform block (if any) first, then the schema order, then the linear
 * sampler (`sLinear`, as render shaders name it) where a texture is filtered (`isFilteredTexture`)
 */
function getKernelBindings(schema: KernelSchema, defines: DefineValues) {
  const lookup = getWgslDefineLookup(getWgslDefines(defines));
  const uniforms = getUniformBlockLayout('object', schema as unknown as RenderableSchema);
  const bindings: KernelBinding[] = [];
  if (uniforms) bindings.push({ kind: 'uniforms', binding: 0 });
  let filtered = false;
  for (const name of Object.keys(schema)) {
    const spec = schema[name];
    const binding = bindings.length;
    if (spec.type === 'storage-buffer') {
      bindings.push({ kind: 'storage-buffer', name, binding, readOnly: spec.access === 'read' });
    } else if (spec.type === 'texture') {
      bindings.push({ kind: 'texture', name, binding, spec });
      if (isFilteredTexture(spec)) filtered = true;
    } else if (spec.type === 'storage-texture') {
      const format = getGPUTextureFormat(spec.format, spec.dataType);
      const access = GPUStorageAccess[spec.access];
      bindings.push({ kind: 'storage-texture', name, binding, format, access, dimension: spec.dimension });
    }
  }
  if (filtered) bindings.push({ kind: 'sampler', binding: bindings.length });
  return { uniforms, bindings, lookup };
}

const GPUStorageAccess: { [k in StorageTextureAccess]: GPUStorageTextureAccess } = {
  write: 'write-only',
  read: 'read-only',
  'read-write': 'read-write',
};

const WgslStorageAccess: { [k in GPUStorageTextureAccess]: string } = {
  'write-only': 'write',
  'read-only': 'read',
  'read-write': 'read_write',
};

/** WGSL declarations of the bindings of `schema` and the `WorkgroupSize*` constants of `code` */
/** The WGSL of a kernel: its own source, or the registered one */
function getKernelSource(code: KernelCode) {
  return code.sources?.wgsl ?? getWgslKernel(code.name);
}

export function getWgslKernelDeclarations(code: KernelCode, schema: KernelSchema, defines: DefineValues) {
  const { uniforms, bindings, lookup } = getKernelBindings(schema, defines);
  const lines: string[] = [];
  const [x, y, z] = code.workgroupSize;
  lines.push(`const WorkgroupSizeX = ${x}u;`, `const WorkgroupSizeY = ${y}u;`, `const WorkgroupSizeZ = ${z}u;`);
  if (uniforms) {
    lines.push('struct KernelParams {');
    for (const m of uniforms.members) lines.push(`    ${m.name}: ${getWgslType(m)},`);
    lines.push('};');
  }
  for (const b of bindings) {
    const at = `@group(0) @binding(${b.binding})`;
    switch (b.kind) {
      case 'uniforms':
        lines.push(`${at} var<uniform> uParams: KernelParams;`);
        break;
      case 'sampler':
        lines.push(`${at} var sLinear: sampler;`);
        break;
      case 'storage-buffer': {
        const spec = schema[b.name] as { element: string };
        lines.push(`${at} var<storage, ${b.readOnly ? 'read' : 'read_write'}> ${b.name}: array<${spec.element}>;`);
        break;
      }
      case 'texture': {
        const type = getWgslTextureType({
          dimension: getTextureDimension(b.spec, lookup),
          sampleType: b.spec.sampleType,
        });
        lines.push(`${at} var ${b.name}: ${type};`);
        break;
      }
      case 'storage-texture':
        lines.push(`${at} var ${b.name}: texture_storage_${b.dimension}<${b.format}, ${WgslStorageAccess[b.access]}>;`);
        break;
    }
  }
  return lines.join('\n');
}

function getBindGroupLayoutEntry(b: KernelBinding, lookup: DefineLookup): GPUBindGroupLayoutEntry {
  const visibility = ShaderStage.COMPUTE;
  switch (b.kind) {
    case 'uniforms':
      return { binding: b.binding, visibility, buffer: { type: 'uniform', hasDynamicOffset: true } };
    case 'sampler':
      return { binding: b.binding, visibility, sampler: { type: 'filtering' } };
    case 'storage-buffer':
      return { binding: b.binding, visibility, buffer: { type: b.readOnly ? 'read-only-storage' : 'storage' } };
    case 'texture': {
      const dimension = getTextureDimension(b.spec, lookup);
      // kernels read textures with `textureLoad`, filtered ones also sampled (`isFilteredTexture`)
      const sampleType =
        b.spec.sampleType === 'float' && !isFilteredTexture(b.spec) ? 'unfilterable-float' : b.spec.sampleType;
      return {
        binding: b.binding,
        visibility,
        texture: { sampleType, viewDimension: dimension === 'cube' ? 'cube' : dimension },
      };
    }
    case 'storage-texture':
      return {
        binding: b.binding,
        visibility,
        storageTexture: { access: b.access, format: b.format, viewDimension: b.dimension },
      };
  }
}

type KernelPipeline = {
  readonly id: number;
  readonly pipeline: GPUComputePipeline;
  readonly layout: GPUBindGroupLayout;
  readonly bindings: KernelBinding[];
  readonly uniforms: ReturnType<typeof getUniformBlockLayout>;
};

function getDefineKey(defines: DefineValues) {
  return [...getWgslDefines(defines)]
    .map(([k, v]) => (v ? `${k}=${v}` : k))
    .sort()
    .join(',');
}

function getKernelKey(code: KernelCode, schema: KernelSchema, defines: DefineValues) {
  return `${code.name}|${getDefineKey(defines)}|${Object.keys(schema).join(',')}`;
}

const EnableDirectives = /^[ \t]*enable [^;]+;/gm;

/** The pipeline descriptor of a kernel, and what its kernels bind */
function getKernelPipelineDescriptor(
  env: WebGPUComputeEnv,
  code: KernelCode,
  schema: KernelSchema,
  defines: DefineValues,
) {
  const source = getKernelSource(code);
  if (!source) throw new Error(`no WGSL source for kernel '${code.name}'`);
  const wgslDefines = getWgslDefines(defines);
  const body = preprocessShader(source, wgslDefines, { expandMacros: true });
  // directives (`enable`) before any declaration
  const directives = body.match(EnableDirectives)?.join('\n') ?? '';
  const declarations = getWgslKernelDeclarations(code, schema, defines);
  const wgsl = `${directives}\n${declarations}\n\n${body.replace(EnableDirectives, '')}`;
  const { device } = env;
  const module = device.createShaderModule({ code: wgsl, label: code.name });
  env.stats.resourceCounts.shader += 1;
  module.getCompilationInfo().then((info) => {
    const lines = wgsl.split('\n');
    for (const m of info.messages) {
      if (m.type !== 'error') continue;
      env.onError(
        `WGSL error in kernel '${code.name}' line ${m.lineNum}: ${m.message}\n  ${lines[m.lineNum - 1]?.trim()}`,
      );
    }
  });
  const { uniforms, bindings, lookup } = getKernelBindings(schema, defines);
  const layout = device.createBindGroupLayout({
    entries: bindings.map((b) => getBindGroupLayoutEntry(b, lookup)),
    label: code.name,
  });
  const descriptor: GPUComputePipelineDescriptor = {
    layout: device.createPipelineLayout({ bindGroupLayouts: [layout], label: code.name }),
    compute: { module, entryPoint: 'main', constants: getOverrideConstants(body, defines, 'main') },
    label: code.name,
  };
  return { descriptor, layout, bindings, uniforms };
}

/** Synchronously, for kernels not prepared: their dispatches must not be skipped, the queue waits for the compile */
function createKernelPipeline(
  env: WebGPUComputeEnv,
  code: KernelCode,
  schema: KernelSchema,
  defines: DefineValues,
): KernelPipeline {
  const { descriptor, layout, bindings, uniforms } = getKernelPipelineDescriptor(env, code, schema, defines);
  const start = isTimingMode ? now() : 0;
  const pipeline = env.device.createComputePipeline(descriptor);
  if (isTimingMode)
    console.log(`Created kernel pipeline ${code.name} synchronously in ${(now() - start).toFixed(2)} ms`);
  env.stats.resourceCounts.kernel += 1;
  return { id: getNextKernelPipelineId(), pipeline, layout, bindings, uniforms };
}

/** The keys of requests (a request's code, schema and defines not changed once made) */
const requestKeys = new WeakMap<KernelRequest, { readonly key: string; readonly defines: DefineValues }>();

/** Its pipeline's key and its define values, kept by the request: asked for again by every unit's work */
function getKernelRequestKey(request: KernelRequest) {
  let entry = requestKeys.get(request);
  if (!entry) {
    const { code, schema, defines: values } = request;
    const defines: DefineValues = {};
    for (const k of Object.keys(values ?? {})) defines[k] = ValueCell.create(values![k] as DefineType);
    entry = { key: getKernelKey(code, schema, defines), defines };
    requestKeys.set(request, entry);
  }
  return entry;
}

/** In the background, see `ComputeContext.prepareKernels` */
function prepareKernelPipelines(
  env: WebGPUComputeEnv,
  pipelines: Map<string, KernelPipeline>,
  compiling: Map<string, Compile>,
  requests: Iterable<KernelRequest>,
): Promise<void> {
  const collecting = env.getCollecting();
  const waits: Promise<void>[] = [];
  for (const request of requests) {
    const { code, schema } = request;
    const { key, defines } = getKernelRequestKey(request);
    if (pipelines.has(key)) continue;
    let compile = compiling.get(key);
    if (!compile) {
      const forget = () => void compiling.delete(key);
      const begin = () => compileKernelPipeline(env, pipelines, key, code, schema, defines).finally(forget);
      compile = new Compile(`kernel pipeline ${code.name}`, begin, forget);
      compiling.set(key, compile);
      collecting?.push(compile);
    }
    if (collecting) continue;
    compile.need(env.pending);
    waits.push(compile.start());
  }
  return waits.length ? Promise.all(waits).then(() => {}) : Promise.resolve();
}

async function compileKernelPipeline(
  env: WebGPUComputeEnv,
  pipelines: Map<string, KernelPipeline>,
  key: string,
  code: KernelCode,
  schema: KernelSchema,
  defines: DefineValues,
) {
  const { descriptor, layout, bindings, uniforms } = getKernelPipelineDescriptor(env, code, schema, defines);
  const start = now();
  try {
    const pipeline = await env.device.createComputePipelineAsync(descriptor);
    if (isTimingMode) console.log(`Compiled kernel pipeline ${code.name} in ${(now() - start).toFixed(2)} ms`);
    // a kernel created meanwhile compiled its own synchronously
    if (pipelines.has(key)) return;
    env.stats.resourceCounts.kernel += 1;
    pipelines.set(key, { id: getNextKernelPipelineId(), pipeline, layout, bindings, uniforms });
  } catch {
    // reported by the synchronous creation of the first kernel using it
  }
}

/** The linear sampler of kernels per device (`sLinear`, clamped to the edge) */
const LinearSamplers = new WeakMap<GPUDevice, GPUSampler>();
function getLinearSampler(device: GPUDevice) {
  let sampler = LinearSamplers.get(device);
  if (!sampler) {
    sampler = device.createSampler({ magFilter: 'linear', minFilter: 'linear', label: 'kernel sLinear' });
    LinearSamplers.set(device, sampler);
  }
  return sampler;
}

/** The bind groups a kernel keeps, of its last binding sets (`createKernel`) */
const KernelBindGroupCacheSize = 4;

function createKernel<S extends KernelSchema>(
  env: WebGPUComputeEnv,
  pipelines: Map<string, KernelPipeline>,
  code: KernelCode,
  schema: S,
  values: KernelValues<S>,
): ComputeKernel {
  const defineValues = () => {
    const d: { [k: string]: DefineValues[string] } = {};
    for (const k of Object.keys(schema)) if (schema[k].type === 'define') d[k] = values[k] as DefineValues[string];
    return d as DefineValues;
  };
  let current: KernelPipeline;
  function getPipeline() {
    const defines = defineValues();
    const key = getKernelKey(code, schema, defines);
    let p = pipelines.get(key);
    if (!p) pipelines.set(key, (p = createKernelPipeline(env, code, schema, defines)));
    return p;
  }
  current = getPipeline();

  const uniformEntries: UniformsList = Object.keys(schema)
    .filter((k) => schema[k].type === 'uniform')
    .map((k) => [k, values[k] as UniformsList[number][1]]);
  const snapshot = current.uniforms ? createUniformSnapshot(env.ring, current.uniforms.size) : undefined;
  const writeUniforms =
    current.uniforms && snapshot
      ? createUniformBlockWriter(
          current.uniforms,
          createUniformBlockData(snapshot.bytes.buffer as ArrayBuffer, 0, current.uniforms.size),
          uniformEntries,
          snapshot.markChanged,
        )
      : undefined;

  /**
   * the bind groups of the last binding sets, the most recent first: a kernel alternating between resources (e.g. the
   * records of a culling phase each) reuses them; keyed by the pipeline's and the resources' ids and versions, compared
   * as numbers (a dispatch builds no string or entries where its set is cached)
   */
  const bindGroups: { readonly key: number[]; readonly group: GPUBindGroup }[] = [];
  const bindKey: number[] = [];
  const isBindKey = (key: readonly number[]) => {
    if (key.length !== bindKey.length) return false;
    for (let i = 0, il = key.length; i < il; ++i) if (key[i] !== bindKey[i]) return false;
    return true;
  };
  function getBindGroup(uniformBuffer: GPUBuffer | undefined) {
    bindKey.length = 0;
    bindKey.push(current.id);
    for (const b of current.bindings) {
      if (b.kind === 'uniforms') {
        bindKey.push(uniformBuffers.get(uniformBuffer!)!);
      } else if (b.kind === 'sampler') {
        bindKey.push(0);
      } else if (b.kind === 'storage-buffer') {
        const buffer = asWebGPUStorageBuffer(values[b.name].ref.value as StorageBuffer);
        bindKey.push(buffer.id, buffer.version);
      } else {
        const texture = asWebGPUTexture(values[b.name].ref.value as never);
        // read before written: allocated (zeros), as a kernel input of undefined contents
        if (b.kind === 'texture') texture.getGPUTexture();
        bindKey.push(texture.id, texture.version);
      }
    }
    for (let i = 0, il = bindGroups.length; i < il; ++i) {
      const cached = bindGroups[i];
      if (!isBindKey(cached.key)) continue;
      if (i > 0) {
        bindGroups.splice(i, 1);
        bindGroups.unshift(cached);
      }
      return cached.group;
    }
    const entries: GPUBindGroupEntry[] = [];
    for (const b of current.bindings) {
      if (b.kind === 'uniforms') {
        entries.push({ binding: b.binding, resource: { buffer: uniformBuffer!, size: current.uniforms!.size } });
      } else if (b.kind === 'sampler') {
        entries.push({ binding: b.binding, resource: getLinearSampler(env.device) });
      } else if (b.kind === 'storage-buffer') {
        const buffer = asWebGPUStorageBuffer(values[b.name].ref.value as StorageBuffer);
        entries.push({ binding: b.binding, resource: buffer.binding });
      } else {
        const texture = asWebGPUTexture(values[b.name].ref.value as never);
        const view = b.kind === 'texture' ? texture.getView() : texture.getAttachmentView();
        if (!view) throw new Error(`texture '${b.name}' of kernel '${code.name}' has no storage`);
        entries.push({ binding: b.binding, resource: view });
      }
    }
    const group = env.device.createBindGroup({ layout: current.layout, entries, label: code.name });
    bindGroups.unshift({ key: bindKey.slice(), group });
    if (bindGroups.length > KernelBindGroupCacheSize) bindGroups.pop();
    return group;
  }

  function prepare(pass: GPUComputePassEncoder) {
    writeUniforms?.();
    const slot = snapshot?.getSlot();
    if (slot && !uniformBuffers.has(slot.buffer)) uniformBuffers.set(slot.buffer, nextUniformBufferId++);
    pass.setPipeline(current.pipeline);
    pass.setBindGroup(0, getBindGroup(slot?.buffer), slot ? [slot.offset] : []);
  }

  let destroyed = false;
  return {
    update: () => {
      current = getPipeline();
    },
    dispatch: (x: number, y = 1, z = 1) => {
      const max = env.device.limits.maxComputeWorkgroupsPerDimension;
      if (x > max || y > max || z > max) {
        throw new Error(`kernel '${code.name}': ${x} × ${y} × ${z} workgroups exceed ${max} per dimension`);
      }
      if (x === 0 || y === 0 || z === 0) return;
      const pass = env.getComputePassEncoder();
      prepare(pass);
      pass.dispatchWorkgroups(x, y, z);
    },
    dispatchIndirect: (buffer: StorageBuffer, byteOffset = 0) => {
      const pass = env.getComputePassEncoder();
      prepare(pass);
      pass.dispatchWorkgroupsIndirect(asWebGPUStorageBuffer(buffer).getGPUBuffer(), byteOffset);
    },
    getByteCount: () => 0,
    destroy: () => {
      if (destroyed) return;
      destroyed = true;
      writeUniforms?.dispose();
      bindGroups.length = 0;
    },
  };
}

/** ids of the uniform ring's buffers, for bind group keys */
const uniformBuffers = new WeakMap<GPUBuffer, number>();
let nextUniformBufferId = 0;

/** The storage buffers a kernel of `schema` binds (one under a condition counted: it may bind it) */
const storageBufferCounts = new WeakMap<KernelSchema, number>();

function getStorageBufferCount(schema: KernelSchema) {
  let count = storageBufferCounts.get(schema);
  if (count === undefined) {
    count = 0;
    for (const k in schema) if (schema[k].type === 'storage-buffer') count += 1;
    storageBufferCounts.set(schema, count);
  }
  return count;
}

export function createWebGPUComputeContext(env: WebGPUComputeEnv): ComputeContext {
  /** pipelines per kernel name, defines and schema */
  const pipelines = new Map<string, KernelPipeline>();
  /** pipelines compiling in the background, or to compile in idle time (`collectCompiles`), by the same key */
  const compiling = new Map<string, Compile>();
  const { limits } = env.device;
  const ownBuffers = new WeakSet<StorageBuffer>();
  const transient = createTransientRing(env);
  return {
    maxStorageBufferSize: Math.min(limits.maxStorageBufferBindingSize, limits.maxBufferSize),
    maxWorkgroupStorageSize: limits.maxComputeWorkgroupStorageSize,
    getStorageBufferByteCount: () => env.storageBufferBytes,
    isKernelSupported: (code, schema) =>
      getKernelSource(code) !== undefined &&
      (!schema || getStorageBufferCount(schema) <= env.device.limits.maxStorageBuffersPerShaderStage),
    createKernel: (code, schema, values) => createKernel(env, pipelines, code, schema, values),
    prepareKernels: (requests) => prepareKernelPipelines(env, pipelines, compiling, requests),
    hasKernels: (requests) => {
      for (const r of requests) if (!pipelines.has(getKernelRequestKey(r).key)) return false;
      return true;
    },
    createBuffer: (byteLength, label) => {
      const buffer = createStorageBuffer(env, byteLength, label);
      ownBuffers.add(buffer);
      return buffer;
    },
    createBufferView: (buffer, byteOffset) => {
      const view = createStorageBufferView(asWebGPUStorageBuffer(buffer), byteOffset);
      if (ownBuffers.has(buffer)) ownBuffers.add(view);
      return view;
    },
    tryCreateBuffer: async (byteLength, label) => {
      env.device.pushErrorScope('out-of-memory');
      const buffer = createStorageBuffer(env, byteLength, label);
      const error = await env.device.popErrorScope();
      if (error) {
        buffer.destroy();
        return undefined;
      }
      ownBuffers.add(buffer);
      return buffer;
    },
    tryCreateBuffers: async (specs) => {
      env.device.pushErrorScope('out-of-memory');
      const buffers = specs.map(({ byteLength, label }) => createStorageBuffer(env, byteLength, label));
      const error = await env.device.popErrorScope();
      if (error) {
        for (const buffer of buffers) buffer.destroy();
        return undefined;
      }
      for (const buffer of buffers) ownBuffers.add(buffer);
      return buffers;
    },
    ownsBuffer: (buffer) => ownBuffers.has(buffer),
    beginComputePass: (options) => env.beginComputePass(options),
    endComputePass: () => env.endComputePass(),
    submit: () => env.flush(),
    get submitCount() {
      return env.getSubmitCount();
    },
    writeTransient: (data, alignment) => transient.write(data, alignment),
  };
}

/** The size of the transient ring's buffers: a write larger gets a buffer of its size */
const TransientBufferSize = 1 << 20;

/**
 * The ranges of `writeTransient`: buffers of `TransientBufferSize` filled in order for one submission, from the first
 * again from the next on (its commands run after those submitted before, its writes too); grown by a buffer where full,
 * a buffer too small for a write replaced (the former released once the commands reading it are submitted). Kept: a
 * few MB at most, by the largest submission's inputs
 */
function createTransientRing(env: WebGPUComputeEnv) {
  const buffers: WebGPUStorageBuffer[] = [];
  let index = 0;
  let offset = 0;
  let submission = -1;
  return {
    write(data: ArrayBufferView, alignment = 256): TransientRange {
      if (alignment < 4 || alignment & (alignment - 1)) throw new Error(`invalid transient alignment ${alignment}`);
      const size = data.byteLength;
      if (size % 4 !== 0) throw new Error(`transient data must be a multiple of 4 bytes, got ${size}`);
      const count = env.getSubmitCount();
      if (count !== submission) {
        submission = count;
        index = 0;
        offset = 0;
      }
      let start = Math.ceil(offset / alignment) * alignment;
      if (index < buffers.length && start + size > buffers[index].byteLength) {
        index += 1;
        start = 0;
      }
      if (index < buffers.length && size > buffers[index].byteLength) {
        // too small: replaced, its ranges of this submission (none: a new buffer is begun empty) kept until submitted
        buffers[index].destroy();
        buffers[index] = createStorageBuffer(env, Math.max(TransientBufferSize, size), 'transient');
      }
      if (index === buffers.length) {
        buffers.push(createStorageBuffer(env, Math.max(TransientBufferSize, size), 'transient'));
      }
      const buffer = buffers[index];
      if (size > 0) buffer.write(data, start);
      offset = start + size;
      return { buffer, byteOffset: start };
    },
  };
}
