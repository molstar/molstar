/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Subject } from 'rxjs';
import type { SegmentedArray } from '../segmented-array.js';
import { type ProgramProps, createFailedProgram, createProgram, type Program } from './program.js';
import { type ShaderType, createShader, type Shader, type ShaderProps } from './shader.js';
import { type GLRenderingContext, isWebGL2 } from './compat.js';
import { createFramebuffer } from './framebuffer.js';
import type { WebGLExtensions } from './extensions.js';
import type { WebGLState } from './state.js';
import {
  type AttributeBuffer,
  createAttributeBuffer,
  type ElementsBuffer,
  createElementsBuffer,
  type AttributeBuffers,
  type PixelPackBuffer,
  createPixelPackBuffer,
} from './buffer.js';
import type { ArrayType, AttributeItemSize, ElementsType, UsageHint } from '../buffer.js';
import { createReferenceCache, type ReferenceItem } from '@molstar/core/util/reference-cache';
import type { WebGLParameters } from './context.js';
import type { GraphicsStats } from '../stats.js';
import { hashString, hashFnv32a } from '@molstar/core/data/util';
import {
  getRuntimeProgramSources,
  onRuntimeProgramRemoved,
  type ProgramStatus,
  ProgramStatusCompiling,
  ProgramStatusReady,
  ProgramStatusUnused,
} from '../runtime-program.js';
import type { DefineValues, ShaderCode } from '../shader-code.js';
import { isDefineIgnored } from './shader-code.js';
import type { RenderableSchema } from '../renderable/schema.js';
import { asGLRenderbuffer, createRenderbuffer, type GLRenderbuffer } from './renderbuffer.js';
import {
  createBackendRenderPassAttachments,
  isTextureAttachment,
  type RenderPassAttachmentsBackend,
} from '../render-pass-attachments.js';
import type { Framebuffer } from './framebuffer.js';
import type { Renderbuffer, RenderbufferAttachment, RenderbufferFormat } from '../renderbuffer.js';
import {
  asGLTexture,
  createTexture,
  createCubeLevelsTexture,
  createCubeTexture,
  type GLTexture,
  registerGLTexture,
} from './texture.js';
import {
  type CubeFaces,
  type CubeLevels,
  decodeImage,
  type Texture,
  type TextureAttachment,
  type TextureFilter,
  type TextureFormat,
  type TextureKind,
  type TextureType,
} from '../texture.js';
import { ValueCell } from '@molstar/core/util';
import { Compile, type CompileJob } from '../compile-job.js';
import { createPendingWork } from '../pending-work.js';
import { type VertexArray, createVertexArray } from './vertex-array.js';
import {
  createUniformArena,
  createUniformBuffer,
  createUniformRingBuffer,
  type UniformArena,
} from './uniform-buffer.js';
import type { UniformBuffer } from '../uniform.js';
import type { UniformBlockLayout } from '../uniform-layout.js';
import type { AttributeLayout } from '../attribute-layout.js';
import { getShaderDeclarations } from './shader-declarations.js';
import { createSharedTextures, type SharedTextures } from '../shared-texture.js';
import { createQuadIndices, getMaxQuadItemCount, LineItems, type QuadIndices } from '../quad-indices.js';
import { getDefineLookup, getDefineValueNames } from '../renderable/schema.js';
import { now } from '@molstar/core/util/now';
import type { ProgramVariant, RenderItem } from '../render-item.js';
import { isTimingMode } from '@molstar/core/util/debug';
import type { DataFormat } from '../renderable/schema.js';
import { createDataTexturePages, type DataTexturePages } from './data-pages.js';
import type { GraphicsLimits, GraphicsResources, PipelineRequest } from '../context.js';

function defineValueHash(v: boolean | number | string): number {
  return typeof v === 'boolean' ? (v ? 1 : 0) : typeof v === 'number' ? v * 10000 : hashString(v);
}

/** The largest shared quad index buffer (`quad-indices.ts`): WebGL buffers are sized by the driver */
const QuadIndicesMaxBytes = 2 ** 31;

/** How often a program linking in idle time is asked for */
const IdlePollMs = 16;

function wrapCached<T extends Resource>(resourceItem: ReferenceItem<T>) {
  const wrapped = {
    ...resourceItem.value,
    destroy: () => {
      resourceItem.free();
    },
  };

  return wrapped;
}

//

interface Resource {
  destroy: () => void;
}

type ResourceName = keyof GraphicsStats['resourceCounts'];

export interface WebGLResources extends GraphicsResources {
  attribute: (
    array: ArrayType | SegmentedArray,
    itemSize: AttributeItemSize,
    divisor: number,
    usageHint?: UsageHint,
  ) => AttributeBuffer;
  elements: (array: ElementsType | SegmentedArray, usageHint?: UsageHint) => ElementsBuffer;
  pixelPack: (format: TextureFormat, type: TextureType) => PixelPackBuffer;
  program: (defineValues: DefineValues, shaderCode: ShaderCode, schema: RenderableSchema) => Program;
  /** Where the programs of `shaderCode` are (`GraphicsContext.getProgramStatus`): finalized here where linked */
  getProgramStatus: (shaderCode: ShaderCode) => ProgramStatus;
  shader: (type: ShaderType, source: string) => Shader;
  texture: (kind: TextureKind, format: TextureFormat, type: TextureType, filter: TextureFilter) => GLTexture;
  /** a framebuffer of the backend (render pass attachments draw with one each, the WebGL compute its own) */
  framebuffer: () => Framebuffer;
  renderbuffer: (
    format: RenderbufferFormat,
    attachment: RenderbufferAttachment,
    width: number,
    height: number,
  ) => GLRenderbuffer;
  cubeTexture: (faces: CubeFaces, mipmaps: boolean, onload?: (errored?: boolean) => void) => GLTexture;
  cubeLevelsTexture: (levels: CubeLevels) => GLTexture;
  /** Textures shared by render items, from `texture` */
  sharedTextures: SharedTextures;
  /** The index buffer of quad items (spheres, cylinders, points), shared by all (`quad-indices.ts`) */
  quadIndices: QuadIndices<ElementsBuffer>;
  /** The index buffer of line items, shared by all */
  lineIndices: QuadIndices<ElementsBuffer>;
  /** The pages of the data arrays (`DataSpec`) of a format, shared by render items (`data-pages.ts`) */
  dataPages: (format: DataFormat) => DataTexturePages;
  vertexArray: (
    layout: AttributeLayout,
    attributeBuffers: AttributeBuffers,
    elementsBuffer?: ElementsBuffer,
  ) => VertexArray;

  destroy: () => void;
  /**
   * Lets go of what holds the resources from outside (the runtime programs' listener, the timers of programs that link),
   * without destroying them: a lost context's, whose objects are gone with it (`destroy({ lost: true })`), so that it can
   * be collected
   */
  detach: () => void;
}

export function createResources(
  gl: GLRenderingContext,
  state: WebGLState,
  stats: GraphicsStats,
  extensions: WebGLExtensions,
  parameters: WebGLParameters,
  uniformBlocks: boolean,
  /** whether the context is lost: its objects are gone, also once the canvas' context is restored (on the same `gl`) */
  isLost: () => boolean = () => false,
): WebGLResources {
  /** how render pass attachments attach to the framebuffers of this backend (skipped where attached already) */
  const attachmentsBackend: RenderPassAttachmentsBackend<Framebuffer> = {
    createTarget: () => wrap('framebuffer', createFramebuffer(gl, extensions, state)),
    destroyTarget: (framebuffer) => framebuffer.destroy(),
    attachColor: (framebuffer, texture, index, layer) =>
      asGLTexture(texture).attachFramebuffer(framebuffer, index as TextureAttachment, layer),
    detachColor: (framebuffer, texture, index) =>
      asGLTexture(texture).detachFramebuffer(framebuffer, index as TextureAttachment),
    attachDepth: (framebuffer, depth) => {
      if (isTextureAttachment(depth)) asGLTexture(depth).attachFramebuffer(framebuffer, 'depth');
      else asGLRenderbuffer(depth).attachFramebuffer(framebuffer);
    },
    detachDepth: (framebuffer, depth) => {
      if (isTextureAttachment(depth)) asGLTexture(depth).detachFramebuffer(framebuffer, 'depth');
      else asGLRenderbuffer(depth).detachFramebuffer(framebuffer);
    },
    setDrawBuffers: (framebuffer, count) => framebuffer.setDrawBuffers(count),
  };
  const sets: { [k in ResourceName]: Set<Resource> } = {
    attribute: new Set<Resource>(),
    elements: new Set<Resource>(),
    pixelPack: new Set<Resource>(),
    uniform: new Set<Resource>(),
    framebuffer: new Set<Resource>(),
    program: new Set<Resource>(),
    renderbuffer: new Set<Resource>(),
    shader: new Set<Resource>(),
    texture: new Set<Resource>(),
    cubeTexture: new Set<Resource>(),
    vertexArray: new Set<Resource>(),
    // compute resources, WebGPU only
    storageBuffer: new Set<Resource>(),
    kernel: new Set<Resource>(),
  };

  function wrap<T extends Resource>(name: ResourceName, resource: T) {
    sets[name].add(resource);
    stats.resourceCounts[name] += 1;
    // the resource's properties as they are, getters too (a spread would read them once: a texture's `type` after
    // `setType` is a getter's), only `destroy` replaced
    const wrapped = Object.defineProperties({} as T, Object.getOwnPropertyDescriptors(resource));
    wrapped.destroy = () => {
      if (!sets[name].has(resource)) return;
      // deleting objects of a lost context through the restored `gl` is an error (INVALID_OPERATION)
      if (!isLost()) resource.destroy();
      sets[name].delete(resource);
      stats.resourceCounts[name] -= 1;
    };
    return wrapped;
  }

  const shaderCache = createReferenceCache(
    (props: ShaderProps) => JSON.stringify(props),
    (props: ShaderProps) => wrap('shader', createShader(gl, props)),
    (shader: Shader) => {
      shader.destroy();
    },
  );

  function getShader(type: ShaderType, source: string) {
    return wrapCached(shaderCache.get({ type, source }));
  }

  const ownTextures = new WeakSet<Texture>();
  const pendingPrograms = new Set<Program>();
  const pending = createPendingWork();
  const outOfMemory = new Subject<string>();

  /** programs linking in parallel (`KHR_parallel_shader_compile`), pending work until they finished */
  const compilingPrograms = new Set<Program>();
  let compiled: (() => void) | undefined;
  function pollCompiling() {
    for (const p of compilingPrograms) if (p.isCompiled()) compilingPrograms.delete(p);
    if (compilingPrograms.size > 0) {
      setTimeout(pollCompiling, 4);
    } else {
      compiled?.();
      compiled = undefined;
    }
  }
  function trackCompiling(program: Program) {
    if (!extensions.parallelShaderCompile || program.isCompiled()) return;
    compilingPrograms.add(program);
    if (compiled) return;
    pending.track(new Promise<void>((resolve) => (compiled = resolve)), 'programs', { compiles: true });
    setTimeout(pollCompiling, 0);
  }

  /** what `collectCompiles` collects, while its plan runs */
  let collecting: CompileJob[] | undefined;
  /** the programs with a job, by id, until it is done or dropped */
  const linkJobs = new Set<number>();
  /**
   * Programs made while collecting that no frame asked for yet, by id: not pending, or the frames would link and wait
   * for them (`linkPrograms`, `finalizePrograms`)
   */
  const plannedPrograms = new Map<number, Program>();
  /** What a frame asks for is no longer only planned: pending, as if made now */
  function usePlanned(id: number, name: string) {
    const program = plannedPrograms.get(id);
    if (!program) return;
    plannedPrograms.delete(id);
    addProgram(program, name);
  }
  /**
   * Links; a runtime program that cannot be (a directive not known) by its status (`getProgramStatus`), not a throw: its
   * code is not the app's to fix at runtime. Returns whether it is linked
   */
  function tryLink(program: Program, name: string) {
    try {
      program.link();
      return true;
    } catch (e) {
      if (!getRuntimeProgramSources(name)) throw e;
      programFailures.set(name, e instanceof Error ? e.message : String(e));
      return false;
    }
  }
  /** Links `program` as pending work, or as a job where compiles are collected */
  function requestLink(program: Program) {
    if (!collecting) {
      program.link();
      trackCompiling(program);
      return;
    }
    const { id } = program;
    if (program.isLinked() || linkJobs.has(id)) return;
    linkJobs.add(id);
    const forget = () => void linkJobs.delete(id);
    collecting.push(
      new Compile(`program ${id} (${program.variant})`, () => linkInIdleTime(program).finally(forget), forget),
    );
  }
  /** Linked without a frame waiting: asked for less often than a frame's (`pollCompiling`) */
  async function linkInIdleTime(program: Program) {
    if (!tryLink(program, programNames.get(program.id) ?? '')) return;
    await new Promise<void>((resolve) => {
      const poll = () => {
        // (forgotten: the context lost, its programs unknown to the one restored)
        if (!linkJobs.has(program.id) || program.isCompiled()) resolve();
        else setTimeout(poll, IdlePollMs);
      };
      setTimeout(poll, IdlePollMs);
    });
  }
  /** Pending until ready: a graphics program linked as frames need it, a compute program at once */
  function addProgram(program: Program, name: string) {
    if (program.variant !== 'compute') {
      pendingPrograms.add(program);
    } else if (tryLink(program, name) && getRuntimeProgramSources(name)) {
      // a runtime program's compile is pending work: drawn once compiled (an image pass waits), no frame blocks on it
      trackCompiling(program);
    }
  }

  function clearCompiling() {
    linkJobs.clear();
    plannedPrograms.clear();
    compilingPrograms.clear();
    compiled?.();
    compiled = undefined;
  }
  /**
   * Hashes of the generated declarations per schema and defined defines: generating them is most of a program lookup,
   * which render items do per variant (cache hits too)
   */
  const declarationHashes = new WeakMap<RenderableSchema, Map<string, readonly [number, number]>>();
  function getDeclarationHashes(schema: RenderableSchema, defineValues: DefineValues) {
    let bySchema = declarationHashes.get(schema);
    if (!bySchema) declarationHashes.set(schema, (bySchema = new Map()));
    const names = getDefineValueNames(defineValues);
    const key = names.join(' ');
    let hashes = bySchema.get(key);
    if (!hashes) {
      const declarations = getShaderDeclarations(schema, isWebGL2(gl), getDefineLookup(names), uniformBlocks);
      hashes = [hashString(declarations.vert), hashString(declarations.frag)];
      bySchema.set(key, hashes);
    }
    return hashes;
  }

  /** the programs by name (`ShaderCode.name`), for their status (`getProgramStatus`) */
  const programsByName = new Map<string, Set<Program>>();
  const programNames = new Map<number, string>();
  /** what a program of a name could not be made of (its source not preprocessed: a directive it does not know) */
  const programFailures = new Map<string, string>();
  // a runtime program removed (its last use released): its failure forgotten with it; its linked programs stay in the
  // cache as every program does, reused where its sources come back (one `ShaderCode` per runtime program)
  const removeRuntimePrograms = onRuntimeProgramRemoved((name) => programFailures.delete(name));

  function getProgramStatus(shaderCode: ShaderCode): ProgramStatus {
    const failure = programFailures.get(shaderCode.name);
    if (failure !== undefined) return { state: 'error', errors: [{ message: failure }] };
    const programs = programsByName.get(shaderCode.name);
    if (!programs || programs.size === 0) return ProgramStatusUnused;
    let compiling = false;
    for (const p of programs) {
      // (what asks for its status draws nothing until it is ready: nothing else would ask for a planned one)
      if (collecting) requestLink(p);
      else usePlanned(p.id, shaderCode.name);
      // linked in the background (parallel compile): finalized once done, without waiting
      if (!p.isCompiled() || !p.finalize(false)) {
        compiling = true;
        continue;
      }
      const errors = p.getErrors();
      if (errors) return { state: 'error', errors };
    }
    const linkFailure = programFailures.get(shaderCode.name);
    if (linkFailure !== undefined) return { state: 'error', errors: [{ message: linkFailure }] };
    return compiling ? ProgramStatusCompiling : ProgramStatusReady;
  }

  const programCache = createReferenceCache(
    (props: ProgramProps) => {
      const array = [props.shaderCode.id];
      const variant = (props.defineValues.dRenderVariant?.ref.value || '') as string;
      Object.keys(props.defineValues).forEach((k) => {
        if (!isDefineIgnored(props.shaderCode, k, variant, props.defineValues)) {
          array.push(hashString(k), defineValueHash(props.defineValues[k].ref.value));
        }
      });
      // generated declarations (incl. attribute locations) depend on the schema and the defines
      const [vert, frag] = getDeclarationHashes(props.schema, props.defineValues);
      array.push(vert, frag);
      return hashFnv32a(array).toString();
    },
    (props: ProgramProps) => {
      let program: Program;
      try {
        program = createProgram(gl, state, extensions, parameters, getShader, props, uniformBlocks, !!collecting);
      } catch (e) {
        if (!getRuntimeProgramSources(props.shaderCode.name)) throw e;
        // its status (`getProgramStatus`), not a throw: a runtime program's code is not the app's to fix at runtime, and
        // its render item is made as any (a failed program never draws)
        const message = e instanceof Error ? e.message : String(e);
        programFailures.set(props.shaderCode.name, message);
        const variant = (props.defineValues.dRenderVariant?.ref.value || '') as string;
        program = createFailedProgram(variant, [{ message }]);
      }
      if (collecting) plannedPrograms.set(program.id, program);
      else addProgram(program, props.shaderCode.name);
      const wrapped = wrap('program', program);
      const { name } = props.shaderCode;
      let named = programsByName.get(name);
      if (!named) programsByName.set(name, (named = new Set()));
      named.add(wrapped);
      programNames.set(wrapped.id, name);
      return wrapped;
    },
    (program: Program) => {
      pendingPrograms.delete(program);
      const name = programNames.get(program.id);
      if (name !== undefined) {
        programNames.delete(program.id);
        const named = programsByName.get(name);
        named?.delete(program);
        if (named?.size === 0) programsByName.delete(name);
      }
      program.destroy();
    },
  );

  let uniformArena: UniformArena | undefined;
  function getUniformArena() {
    if (!isWebGL2(gl)) {
      throw new Error('WebGL2 is required for uniform buffers');
    }
    if (!uniformArena) uniformArena = createUniformArena(gl, state);
    return uniformArena;
  }

  function uniformBuffer(layout: UniformBlockLayout) {
    return wrap('uniform', createUniformBuffer(getUniformArena(), layout));
  }

  const materialUniformBufferCache = createReferenceCache(
    (props: { materialId: number; shader: string; layout: UniformBlockLayout }) =>
      `${props.materialId}|${props.shader}|${props.layout.hash}`,
    (props: { materialId: number; shader: string; layout: UniformBlockLayout }) => uniformBuffer(props.layout),
    (buffer: UniformBuffer) => {
      buffer.destroy();
    },
  );

  const limits: GraphicsLimits = {
    maxTextureSize: parameters.maxTextureSize,
    max3dTextureSize: parameters.max3dTextureSize,
    maxRenderbufferSize: parameters.maxRenderbufferSize,
    maxDrawBuffers: parameters.maxDrawBuffers,
    maxTextureImageUnits: parameters.maxTextureImageUnits,
    maxQuadItemCount: getMaxQuadItemCount(QuadIndicesMaxBytes),
    maxLineItemCount: getMaxQuadItemCount(QuadIndicesMaxBytes, LineItems),
  };

  function texture(kind: TextureKind, format: TextureFormat, type: TextureType, filter: TextureFilter) {
    const texture = registerGLTexture(
      wrap('texture', createTexture(gl, extensions, kind, format, type, filter, state)),
    );
    ownTextures.add(texture);
    return texture;
  }

  // gone with the resources: a restored context gets new ones (§6)
  const sharedTextures = createSharedTextures((spec) => texture(spec.kind, spec.format, spec.dataType, spec.filter));
  // counted with the elements buffers
  const quadIndices = createQuadIndices(
    (indices) => wrap('elements', createElementsBuffer(gl, indices)),
    (buffer) => buffer.destroy(),
    QuadIndicesMaxBytes,
  );
  const lineIndices = createQuadIndices(
    (indices) => wrap('elements', createElementsBuffer(gl, indices)),
    (buffer) => buffer.destroy(),
    QuadIndicesMaxBytes,
    LineItems,
  );

  // gone with the resources, their textures with the others
  const dataPages: { [F in DataFormat]?: DataTexturePages } = {};
  // WebGL1 has no integer textures: `rgb32f-i32` and `rgba16i` as floats, converted where written (`data-pages.ts`)
  const asFloats = (format: DataFormat) => !isWebGL2(gl) && (format === 'rgb32f-i32' || format === 'rgba16i');
  const createDataPageTexture = (format: DataFormat) =>
    format === 'rgba32f' || asFloats(format)
      ? texture('image-float32', 'rgba', 'float', 'nearest')
      : format === 'rgb32f-i32'
        ? // the words as one `RGBA32I` texel (WebGL2)
          texture('image-int32', 'rgba', 'int', 'nearest')
        : format === 'rgba16i'
          ? // int16 x 4 as one `RG32I` texel (WebGL2)
            texture('image-int32', 'rg', 'int', 'nearest')
          : texture('image-uint8', format === 'r8' ? 'r' : 'rgba', 'ubyte', 'nearest');

  return {
    limits,
    dataPages: (format: DataFormat) =>
      (dataPages[format] ??= createDataTexturePages(
        format,
        createDataPageTexture,
        parameters.maxTextureSize,
        asFloats(format) ? 16 : undefined,
      )),
    attribute: (
      array: ArrayType | SegmentedArray,
      itemSize: AttributeItemSize,
      divisor: number,
      usageHint?: UsageHint,
    ) => {
      return wrap('attribute', createAttributeBuffer(gl, state, extensions, array, itemSize, divisor, usageHint));
    },
    elements: (array: ElementsType | SegmentedArray, usageHint?: UsageHint) => {
      return wrap('elements', createElementsBuffer(gl, array, usageHint));
    },
    pixelPack: (format: TextureFormat, type: TextureType) => {
      if (!isWebGL2(gl)) {
        throw new Error('WebGL2 is required for pixel-pack buffers');
      }
      return wrap('pixelPack', createPixelPackBuffer(gl, extensions, format, type));
    },
    uniformBuffer,
    uniformRingBuffer: (layout: UniformBlockLayout) => {
      return wrap('uniform', createUniformRingBuffer(getUniformArena(), layout));
    },
    materialUniformBuffer: (materialId: number, shader: string, layout: UniformBlockLayout) => {
      // -1 means unique material, no sharing possible
      if (materialId === -1) return uniformBuffer(layout);
      const item = materialUniformBufferCache.get({ materialId, shader, layout });
      // released when its last user is: a material's buffer is cheap to make again, unlike shaders and programs,
      // whose caches keep them until the context goes (`clear` drops the entries no one uses)
      return {
        ...item.value,
        destroy: () => {
          item.free();
          materialUniformBufferCache.clear();
        },
      };
    },
    framebuffer: () => {
      return wrap('framebuffer', createFramebuffer(gl, extensions, state));
    },
    renderPassAttachments: (color, depth) => createBackendRenderPassAttachments(attachmentsBackend, color, depth),
    program: (defineValues: DefineValues, shaderCode: ShaderCode, schema: RenderableSchema) => {
      const item = programCache.get({ defineValues, shaderCode, schema });
      if (!collecting) usePlanned(item.value.id, shaderCode.name);
      return wrapCached(item);
    },
    getProgramStatus,
    renderbuffer: (format: RenderbufferFormat, attachment: RenderbufferAttachment, width: number, height: number) => {
      return wrap('renderbuffer', createRenderbuffer(gl, format, attachment, width, height, state));
    },
    shader: getShader,
    texture,
    sharedTextures,
    quadIndices,
    lineIndices,
    ownsTexture: (texture: Texture) => ownTextures.has(texture),
    cubeTexture: (faces: CubeFaces, mipmaps: boolean, onload?: (errored?: boolean) => void) => {
      // settles once: a face that fails to load reports an error of its own
      let settle: (() => void) | undefined;
      pending.track(new Promise<void>((resolve) => (settle = resolve)), 'cube texture');
      // `onload` before settling, so that work waiting for the faces sees what `onload` did
      const texture = createCubeTexture(gl, faces, mipmaps, (errored) => {
        onload?.(errored);
        settle?.();
        settle = undefined;
      });
      return registerGLTexture(wrap('cubeTexture', texture));
    },
    cubeLevelsTexture: (levels: CubeLevels) =>
      registerGLTexture(wrap('cubeTexture', createCubeLevelsTexture(gl, extensions, levels))),
    vertexArray: (layout: AttributeLayout, attributeBuffers: AttributeBuffers, elementsBuffer?: ElementsBuffer) => {
      return wrap('vertexArray', createVertexArray(gl, state, extensions, layout, attributeBuffers, elementsBuffer));
    },

    getByteCounts: () => {
      let texture = 0;
      sets.texture.forEach((r) => {
        texture += (r as Texture).getByteCount();
      });

      let cubeTexture = 0;
      sets.cubeTexture.forEach((r) => {
        cubeTexture += (r as Texture).getByteCount();
      });

      let attribute = 0;
      sets.attribute.forEach((r) => {
        attribute += (r as AttributeBuffer).getByteCount();
      });

      let elements = 0;
      sets.elements.forEach((r) => {
        elements += (r as ElementsBuffer).getByteCount();
      });

      let pixelPack = 0;
      sets.pixelPack.forEach((r) => {
        pixelPack += (r as PixelPackBuffer).getByteCount();
      });

      const uniform = uniformArena?.getByteCount() ?? 0;

      let renderbuffer = 0;
      sets.renderbuffer.forEach((r) => {
        renderbuffer += (r as Renderbuffer).getByteCount();
      });

      // no storage buffers on WebGL
      return { texture, cubeTexture, attribute, elements, pixelPack, uniform, renderbuffer, storageBuffer: 0 };
    },

    pending,
    outOfMemory,
    loadImage: (texture: Texture, source: string, cell?: ValueCell<Texture>, label = 'image') => {
      const load = decodeImage(source).then((image) => {
        // uploaded with `UNPACK_COLORSPACE_CONVERSION_WEBGL` `NONE`
        texture.load(image);
        if (cell) ValueCell.update(cell, texture);
      });
      return pending.track(load, label);
    },

    linkPrograms: (variants?: ProgramVariant[]) => {
      for (const p of pendingPrograms) {
        if (variants && !variants.includes(p.variant)) continue;
        requestLink(p);
      }
    },
    preparePipelines: (requests: Iterable<PipelineRequest>) => {
      for (const { item, variant } of requests) {
        requestLink((item as RenderItem<ProgramVariant>).getProgram(variant) as Program);
      }
      return collecting ? Promise.resolve() : pending.whenReady();
    },
    arePipelinesReady: (requests: Iterable<PipelineRequest>) => {
      for (const { item, variant } of requests) {
        const program = (item as RenderItem<ProgramVariant>).getProgram(variant) as Program;
        // compiled is enough: a program is finalized only as it is first drawn with
        if (!program.isReady() && !(program.isLinked() && program.isCompiled())) return false;
      }
      return true;
    },
    get isCollecting() {
      return !!collecting;
    },
    collectCompiles: (plan: () => void) => {
      const jobs: CompileJob[] = [];
      collecting = jobs;
      try {
        plan();
      } catch (e) {
        // else later plans take them for asked for
        for (const job of jobs) job.drop();
        throw e;
      } finally {
        collecting = undefined;
      }
      return jobs;
    },
    finalizePrograms: (variants?: ProgramVariant[], isSynchronous?: boolean) => {
      let isReady = true;
      let pendingCount = 0;
      for (const p of pendingPrograms) {
        if (p.isReady()) pendingPrograms.delete(p);
        if (!variants || variants.includes(p.variant)) {
          isReady = false;
          pendingCount += 1;
        }
      }
      if (isReady) return true;

      let linkStatus = true;
      let finalizedCount = 0;
      const t = now();
      for (const p of pendingPrograms) {
        if (variants && !variants.includes(p.variant)) continue;
        if (!p.finalize(isSynchronous)) {
          linkStatus = false;
        } else {
          pendingPrograms.delete(p);
          finalizedCount += 1;
        }
        if (!isSynchronous && now() - t > 16) {
          linkStatus = false;
          break;
        }
      }

      if (isTimingMode) {
        console.log(
          `Finalized ${finalizedCount} of ${pendingCount} programs (${variants ? variants.join(', ') : 'all'}) in ${(now() - t).toFixed(2)} ms`,
        );
      }

      return linkStatus;
    },

    detach: () => {
      removeRuntimePrograms();
      // the polls ended: the canvas's restored context knows none of these programs
      clearCompiling();
    },
    destroy: () => {
      removeRuntimePrograms();
      programFailures.clear();
      clearCompiling();
      pending.clear();
      sharedTextures.destroy();
      sets.attribute.forEach((r) => r.destroy());
      sets.elements.forEach((r) => r.destroy());
      sets.pixelPack.forEach((r) => r.destroy());
      sets.uniform.forEach((r) => r.destroy());
      sets.framebuffer.forEach((r) => r.destroy());
      sets.renderbuffer.forEach((r) => r.destroy());
      sets.shader.forEach((r) => r.destroy());
      sets.program.forEach((r) => r.destroy());
      sets.vertexArray.forEach((r) => r.destroy());
      sets.texture.forEach((r) => r.destroy());
      sets.cubeTexture.forEach((r) => r.destroy());

      shaderCache.clear();
      programCache.clear();
      materialUniformBufferCache.clear();
      uniformArena?.destroy();
      pendingPrograms.clear();
    },
  };
}
