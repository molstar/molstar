/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type {
  GraphicsContext,
  PipelineRequest,
  RenderPassOptions,
  RenderPassTarget,
  RenderTargetType,
  TargetDescriptor,
} from '@molstar/graphics/gl/context';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { KernelRequest } from '@molstar/graphics/gl/compute';
import type { ComputeRenderable } from '@molstar/graphics/gl/renderable';
import type { ClearValues, RenderState } from '@molstar/graphics/gl/render-state';
import type { Renderer } from '@molstar/graphics/gl/renderer';
import type { Scene } from '@molstar/graphics/gl/scene';

/**
 * What the passes draw, written once (their `plan` methods) and interpreted twice: rendering draws it, preparing
 * collects the pipelines it draws with (`resources.preparePipelines`) without drawing anything.
 *
 * A plan runs its control flow under both. Code that only matters for drawing (per-frame uniforms, viewports, clears,
 * timers, readbacks) goes behind `drawing`; code that selects programs or targets (props applied to renderables, e.g.
 * defines, and attachment changes, which change the formats of targets) runs in both. Every target a frame draws into
 * is begun in both, also for a clear only: plans name the targets that keep their storage (`PassTargets`).
 *
 * A switch of a target's type (`setType`) is made by drawing only: preparing records it, the targets described as of
 * it, so that a plan for other props or a stand-in scene leaves the live targets and their contents as they are.
 */
export interface PassBuilder {
  /** true when rendering, false when preparing */
  readonly drawing: boolean;
  /** starts a render pass on `target` (preparing: the target the following draws are collected for) */
  begin(target: RenderPassTarget, options?: RenderPassOptions): void;
  /**
   * switches the colour type of `target` (`RenderTarget.setType`, a texture's `Texture.setType`): drawing makes it,
   * preparing records it (the target described as of it, its storage and contents kept)
   */
  setType(target: RenderTarget | Texture, type: RenderTargetType): void;
  /** the type of `target` as the plan has it (preparing: as recorded by `setType`) */
  typeOf(target: RenderTarget): RenderTargetType;
  /**
   * a renderer pass over `group`, `draw` draws it (`collect` describes it); `all`: prepare also the objects the pass
   * leaves out in their current state (e.g. unmarked objects for the marking mask)
   */
  renderer(pass: Renderer.Pass, group: Scene.Group, draw: () => void, all?: boolean): void;
  /** a full-screen renderable drawn with `state` */
  quad(renderable: ComputeRenderable<any>, state: RenderState): void;
  /**
   * a clear of `values` (which attachments: their values are not needed) inside the pass, `draw` clears (preparing:
   * what the clear needs, e.g. a WebGPU clear draw's pipeline, `GraphicsContext.prepareClear`)
   */
  clear(values: ClearValues, draw: () => void): void;
  /**
   * compute work outside render passes: `run` dispatches kernels of `kernels` (drawing only), preparing compiles
   * their pipelines (`ComputeContext.prepareKernels`). Planned only where the backend has them (`graphics.compute`)
   */
  compute(kernels: readonly KernelRequest[], run: () => void): void;
}

/** Whether `t` is a render target, not a texture (a texture has no `getType`) */
const isRenderTarget = (t: RenderTarget | Texture): t is RenderTarget => 'getType' in t;

/** The texture types of the render target types (`Texture.setType`) */
const TextureTypes = { uint8: 'ubyte', fp16: 'fp16', float32: 'float' } as const;

/** `setType` as drawing makes it: in place */
export function setTargetType(target: RenderTarget | Texture, type: RenderTargetType) {
  if (isRenderTarget(target)) target.setType(type);
  else if (target.setType) target.setType(TextureTypes[type]);
  else throw new Error("the backend's textures have a fixed type");
}

/** `typeOf` of a plan that switches nothing: the target's own */
const ownType = (target: RenderTarget) => target.getType();

/** Draws the plan */
export function createRenderBuilder(graphics: GraphicsContext): PassBuilder {
  return {
    drawing: true,
    begin: (target, options) => graphics.beginRenderPass(target, options),
    setType: setTargetType,
    typeOf: ownType,
    renderer: (_pass, _group, draw) => draw(),
    quad: (renderable, state) => {
      graphics.setRenderState(state);
      renderable.render();
    },
    clear: (_values, draw) => draw(),
    compute: (_kernels, run) => run(),
  };
}

/**
 * Requests the pipelines of the plan as it runs: a render item's program depends on its current defines and textures,
 * which a plan may change between draws (e.g. a blur kernel size per mip level), so each request is made right away
 */
export interface PrepareBuilder extends PassBuilder {
  /** the requests made so far */
  readonly requests: PipelineRequest[];
  /** whether what was asked to be `checked` was compiled as it was requested */
  readonly isCompiled: boolean;
  /** resolves when the requested pipelines (and other pending work) are ready */
  whenReady(): Promise<void>;
}

/**
 * The requests of a renderer pass over `group`, `undefined` for the renderer's own (`renderer.collect`); e.g. for
 * objects described by signatures instead of the group's renderables (`Canvas3D.precompile`)
 */
export type PrepareCollect = (
  pass: Renderer.Pass,
  group: Scene.Group,
  target: TargetDescriptor,
  options: Renderer.CollectOptions,
) => PipelineRequest[] | undefined;

/**
 * What `PrepareBuilder.isCompiled` is of: the passes' own programs and kernels, or the objects' programs too (not their
 * kernels: without them they are drawn another way)
 */
export type PrepareChecked = 'passes' | 'all';

export function createPrepareBuilder(
  graphics: GraphicsContext,
  renderer: Renderer,
  collect?: PrepareCollect,
  checked?: PrepareChecked,
): PrepareBuilder {
  let target: TargetDescriptor | undefined;
  const getTarget = () => {
    if (!target) throw new Error('draw outside of a render pass');
    return target;
  };
  const requests: PipelineRequest[] = [];
  let isCompiled = true;
  const request = (r: PipelineRequest[], isChecked: boolean) => {
    for (const x of r) requests.push(x);
    graphics.resources.preparePipelines(r);
    // (at once: the plan may change the defines of a renderable it draws with again)
    if (isChecked && isCompiled) isCompiled = graphics.resources.arePipelinesReady(r);
  };
  // the kernels of the renderer passes (the objects' culling, the sphere raster) and of `compute`, each once: their
  // compiling is pending work
  const kernels = new Set<readonly KernelRequest[]>();
  const prepareKernels = (k: readonly KernelRequest[]) => {
    if (kernels.has(k)) return;
    kernels.add(k);
    graphics.compute?.prepareKernels(k);
  };
  const collected = new Set<readonly KernelRequest[]>();
  const options = { all: false, kernels: collected };
  // the switches the plan made, by texture id: described as of them, not made
  const types = new Map<number, RenderTargetType>();
  return {
    drawing: false,
    requests,
    get isCompiled() {
      return isCompiled;
    },
    whenReady: () => graphics.resources.pending.whenReady(),
    begin: (t, options) => {
      target = graphics.describeTarget(t, types.size > 0 ? { ...options, types } : options);
    },
    setType: (t, type) => {
      types.set(isRenderTarget(t) ? t.texture.id : t.id, type);
    },
    typeOf: (t) => types.get(t.texture.id) ?? t.getType(),
    renderer: (pass, group, _draw, all) => {
      const target = getTarget();
      options.all = !!all;
      request(
        collect?.(pass, group, target, options) ?? renderer.collect(pass, group, target, options),
        checked === 'all',
      );
      for (const k of collected) prepareKernels(k);
      collected.clear();
    },
    quad: (renderable, state) =>
      request([{ item: renderable.renderItem, variant: 'compute', state, target: getTarget() }], !!checked),
    clear: (values) => graphics.prepareClear?.(getTarget(), values),
    compute: (k) => {
      prepareKernels(k);
      if (checked && isCompiled) isCompiled = graphics.compute?.hasKernels(k) ?? true;
    },
  };
}
