/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { MediabunnyBackend } from './backends/mediabunny.js';
import { resolveVideoParams, type VideoRendererBackend, type VideoResult } from './backend.js';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { PluginStateAnimation } from '@molstar/plugin/state/animation/model';
import { PluginContext } from '@molstar/plugin/context';
import { RuntimeContext } from '@molstar/core/task';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import type { MultiSampleProps } from '@molstar/graphics/canvas3d/passes/multi-sample';
import type { IlluminationProps } from '@molstar/graphics/canvas3d/passes/params';

/**
 * The frames' multi-sample level by default (4 samples): below a still's (the screenshot's 4, 16 samples), as a video
 * frame is seen for a moment; edges smooth from level 2 on stills, and the render about half of level 4's
 */
export const DefaultVideoSampleLevel = 2;

/**
 * The progress message after `done` of `total` frames in `elapsedMs`: the time left at the pace so far, once there is
 * one to tell (5 frames and half a second: the first frames include the start's work)
 */
export function renderingMessage(done: number, total: number, elapsedMs: number) {
  if (done < 5 || elapsedMs < 500 || done >= total) return 'Rendering...';
  const seconds = Math.ceil(((total - done) * elapsedMs) / done / 1000);
  if (seconds < 60) return `Rendering... about ${seconds} s left`;
  const minutes = Math.floor(seconds / 60);
  return `Rendering... about ${minutes} min ${seconds % 60} s left`;
}

export interface VideoEncoderParams<A extends PluginStateAnimation = PluginStateAnimation> {
  pass: {
    updateBackground(): Promise<void>;
    getImageData(
      ctx: RuntimeContext,
      width: number,
      height: number,
      viewport?: Viewport,
    ): Promise<{ data: Uint8Array | Uint8ClampedArray }>;
    /**
     * The image as a `VideoFrame` on the GPU (an `ImagePass`'s: WebGPU, opaque), no readback; undefined where it can't
     * be (read back then, `getImageData`)
     */
    getVideoFrame?(
      ctx: RuntimeContext,
      width: number,
      height: number,
      viewport: Viewport | undefined,
      init: VideoFrameInit,
    ): Promise<VideoFrame | undefined>;
    /**
     * its multi-sampling and illumination (an `ImagePass`'s), set for the export where `sampleLevel` and
     * `illuminationIterations` are given
     */
    readonly props?: { readonly multiSample: MultiSampleProps; readonly illumination?: IlluminationProps };
    setProps?(props: { multiSample?: MultiSampleProps; illumination?: IlluminationProps }): void;
    /** the time of its images (an `ImagePass`'s, `EffectIO.time`): each frame's, from the video's start */
    time?: number;
  };
  customBackground?: Color;
  animation: PluginStateAnimation.Instance<A>;
  width: number;
  height: number;
  viewport: Viewport;
  /** default is 30 */
  fps?: number;
  /**
   * Multi-sample level of the frames: `2^level` samples each, one at 0 (`MultiSampleProps.sampleLevel`); the pass's
   * where undefined (the screenshot's)
   */
  sampleLevel?: number;
  /**
   * Illumination's iterations per frame where it is on: `2^x` (`IlluminationProps.maxIterations`); the pass's where
   * undefined (the screenshot's, the canvas's)
   */
  illuminationIterations?: number;
  /** Defaults to Mediabunny; explicitly import a backend for environments without WebCodecs. */
  backend?: VideoRendererBackend;
  backendParams?: Record<string, any>;
}

export async function encodeVideoAnimation<A extends PluginStateAnimation>(
  plugin: PluginContext,
  ctx: RuntimeContext,
  params: VideoEncoderParams<A>,
): Promise<VideoResult> {
  await ctx.update({ message: 'Initializing...', isIndeterminate: true });

  validateViewport(params);
  const durationMs = PluginStateAnimation.getDuration(plugin, params.animation);
  if (durationMs === void 0) {
    throw new Error('The animation does not have the duration specified.');
  }

  const backend = params.backend ?? MediabunnyBackend;
  const fps = params.fps ?? 30;
  if (!Number.isFinite(fps) || fps <= 0) throw new Error('Frame rate must be positive.');
  if (!Number.isFinite(durationMs) || durationMs <= 0) throw new Error('Animation duration must be positive.');
  const { width, height } = params;
  const alignment = backend.dimensionAlignment;
  const vw = Math.floor(params.viewport.width / alignment) * alignment;
  const vh = Math.floor(params.viewport.height / alignment) * alignment;
  if (vw <= 0 || vh <= 0) throw new Error('Video dimensions must be positive.');
  const normalizedViewport: Viewport = { ...params.viewport, width: vw, height: vh };
  const config = { width: vw, height: vh, fps };
  const values = await resolveVideoParams(backend, config, params.backendParams);
  const encoder = await backend.create(config, values);

  const loop = plugin.animationLoop;
  const canvasProps = plugin.canvas3d?.props;
  const { pass, sampleLevel } = params;
  const multiSample = sampleLevel !== undefined && pass.setProps ? pass.props?.multiSample : undefined;
  const { illuminationIterations } = params;
  const illumination = illuminationIterations !== undefined && pass.setProps ? pass.props?.illumination : undefined;
  const wasAnimating = loop.isAnimating;
  let stoppedAnimation = true;

  try {
    loop.stop();
    loop.resetTime(0);

    if (multiSample) {
      const mode = sampleLevel! > 0 ? 'on' : 'off';
      pass.setProps!({ multiSample: { ...multiSample, mode, sampleLevel: sampleLevel! } });
    }
    if (illumination) {
      pass.setProps!({ illumination: { ...illumination, maxIterations: illuminationIterations! } });
    }
    if (params.customBackground !== void 0) {
      plugin.canvas3d?.setProps(
        { renderer: { backgroundColor: params.customBackground }, transparentBackground: false },
        true,
      );
    }

    // a whole number of frames as such, not one more where the product rounds a hair above it (the last frame then of
    // no or negative duration, which the encoder refuses)
    const N = Math.max(1, Math.ceil((durationMs * fps) / 1000 - 1e-6));
    const dt = 1000 / fps;

    await ctx.update({ message: 'Rendering...', isIndeterminate: false, current: 0, max: N });
    await params.pass.updateBackground();

    stoppedAnimation = false;
    await plugin.managers.animation.play(params.animation.definition, params.animation.params);
    // frames on the GPU where the pass gives them and the encoder takes them (WebGPU, opaque), else read back; once one
    // can't be, the rest read back too
    let onGpu = !!pass.getVideoFrame && !!encoder.addVideoFrame;
    // the frames' pace so far, for the time left in the progress message
    const start = now();
    for (let i = 0; i < N; i++) {
      await loop.tick(i * dt, {
        isSynchronous: true,
        animation: { currentFrame: i, frameCount: N - 1 },
        manualDraw: true,
        updateControls: true,
      });
      const timestamp = i / fps;
      const duration = Math.min(dt, durationMs - i * dt) / 1000;
      // the effects running with the time (a shader background) at this frame's
      pass.time = i * dt;
      if (onGpu) {
        const frame = await pass.getVideoFrame!(ctx, width, height, normalizedViewport, {
          timestamp: Math.trunc(timestamp * 1e6),
          duration: Math.trunc(duration * 1e6) || undefined,
        });
        if (frame) {
          await encoder.addVideoFrame!(frame, timestamp, duration);
          if (ctx.shouldUpdate)
            await ctx.update({ message: renderingMessage(i + 1, N, now() - start), current: i + 1 });
          continue;
        }
        onGpu = false;
      }
      const image = await params.pass.getImageData(ctx, width, height, normalizedViewport);
      await encoder.addFrame(image.data, timestamp, duration);

      if (ctx.shouldUpdate) {
        await ctx.update({ message: renderingMessage(i + 1, N, now() - start), current: i + 1 });
      }
    }
    await ctx.update({ message: 'Applying finishing touches...', isIndeterminate: true });
    await plugin.managers.animation.stop();
    stoppedAnimation = true;
    return await encoder.finalize();
  } finally {
    try {
      await encoder.dispose();
    } finally {
      pass.time = undefined;
      if (multiSample) pass.setProps!({ multiSample });
      if (illumination) pass.setProps!({ illumination });
      if (params.customBackground !== void 0) {
        plugin.canvas3d?.setProps({
          renderer: { backgroundColor: canvasProps?.renderer!.backgroundColor },
          transparentBackground: canvasProps?.transparentBackground,
        });
      }
      try {
        if (!stoppedAnimation) await plugin.managers.animation.stop();
      } finally {
        if (wasAnimating) loop.start();
      }
    }
  }
}

function validateViewport(params: VideoEncoderParams) {
  if (
    [params.width, params.height, params.viewport.width, params.viewport.height].some(
      (v) => !Number.isInteger(v) || v <= 0,
    ) ||
    [params.viewport.x, params.viewport.y].some((v) => !Number.isInteger(v) || v < 0)
  ) {
    throw new Error('Invalid video dimensions or viewport.');
  }
  if (
    params.viewport.x + params.viewport.width > params.width ||
    params.viewport.y + params.viewport.height > params.height
  ) {
    throw new Error('Viewport exceeds the canvas dimensions.');
  }
}
