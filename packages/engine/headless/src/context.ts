/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { PassRegistry } from '@molstar/graphics/canvas3d/passes/pass-set';
import fs from 'fs';
import type { PNG } from 'pngjs'; // Only import type here, the actual import must be provided by the caller

import type { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import type { PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { Task } from '@molstar/core/task';
import { PluginContext } from '@molstar/engine/context';
import { PluginStateSnapshotManager } from '@molstar/engine/state/manager/snapshots';
import type { PluginSpec } from '@molstar/engine/spec';
import {
  type ExternalModules,
  type JpegBufferRet,
  HeadlessScreenshotHelper,
  type HeadlessScreenshotHelperOptions,
  type RawImageData,
} from '@molstar/engine-headless/screenshot';

/** PluginContext that can be used in Node.js (without DOM) */
export class HeadlessPluginContext extends PluginContext {
  renderer: HeadlessScreenshotHelper;

  /** External modules (`gl` and optionally `pngjs` and `jpeg-js`) must be provided to the constructor (this is to avoid Mol* being dependent on these packages which are only used here) */
  constructor(
    externalModules: ExternalModules,
    spec: PluginSpec,
    canvasSize: { width: number; height: number } = { width: 640, height: 480 },
    rendererOptions?: HeadlessScreenshotHelperOptions,
    renderer?: HeadlessScreenshotHelper,
  ) {
    super(spec);
    // the canvas draws the plugin's effects and passes (those of its registry entries), or those given (as `create`)
    this.renderer =
      renderer ??
      new HeadlessScreenshotHelper(externalModules, canvasSize, undefined, {
        ...rendererOptions,
        effects: rendererOptions?.effects ?? this.canvas3dEffects,
        passes: rendererOptions?.passes ?? this.canvas3dPasses,
      });
    (this.canvas3d as Canvas3D) = this.renderer.canvas3d;
    // a renderer made before (`create`): the plugin's are the canvas's, filled by the registry entries at `init`
    (this as { canvas3dEffects: EffectList }).canvas3dEffects = this.renderer.canvas3d.effects;
    const passes = this.renderer.canvas3dContext?.passes.set;
    if (passes) (this as { canvas3dPasses: PassRegistry }).canvas3dPasses = passes;
    // its props (transparency, pick scale) are set through the plugin (`setCanvas3DContextProps`, state snapshots)
    (this.canvas3dContext as Canvas3DContext | undefined) = this.renderer.canvas3dContext;
    // told as the viewer's would be: behaviors waiting for a canvas (one following the camera) get this one
    if (this.canvas3d) this.canvas3dReady();
  }

  /** Like the constructor, also for the `webgpu` backend (`rendererOptions.backend`), whose device is requested asynchronously */
  static async create(
    externalModules: ExternalModules,
    spec: PluginSpec,
    canvasSize: { width: number; height: number } = { width: 640, height: 480 },
    rendererOptions?: HeadlessScreenshotHelperOptions,
  ) {
    // empty: the spec's registry entries list them (`PluginContext.canvas3dEffects`, `canvas3dPasses`)
    const renderer = await HeadlessScreenshotHelper.create(externalModules, canvasSize, {
      ...rendererOptions,
      effects: rendererOptions?.effects ?? new EffectList(),
      passes: rendererOptions?.passes ?? new PassRegistry(),
    });
    return new HeadlessPluginContext(externalModules, spec, canvasSize, rendererOptions, renderer);
  }

  /** Render the current plugin state and save to a PNG or JPEG file */
  async saveImage(
    outPath: string,
    imageSize?: { width: number; height: number },
    props?: Partial<PostprocessingProps>,
    format?: 'png' | 'jpeg',
    jpegQuality = 90,
  ) {
    const task = Task.create('Render Screenshot', async (ctx) => {
      this.canvas3d!.commit(true);
      return await this.renderer.saveImage(ctx, outPath, imageSize, props, format, jpegQuality);
    });
    return this.runTask(task);
  }

  /** Render the current plugin state and return as raw image data */
  async getImageRaw(
    imageSize?: { width: number; height: number },
    props?: Partial<PostprocessingProps>,
  ): Promise<RawImageData> {
    const task = Task.create('Render Screenshot', async (ctx) => {
      this.canvas3d!.commit(true);
      return await this.renderer.getImageRaw(ctx, imageSize, props);
    });
    return this.runTask(task);
  }

  /** Render the current plugin state and return as a PNG object */
  async getImagePng(imageSize?: { width: number; height: number }, props?: Partial<PostprocessingProps>): Promise<PNG> {
    const task = Task.create('Render Screenshot', async (ctx) => {
      this.canvas3d!.commit(true);
      return await this.renderer.getImagePng(ctx, imageSize, props);
    });
    return this.runTask(task);
  }

  /** Render the current plugin state and return as a JPEG object */
  async getImageJpeg(
    imageSize?: { width: number; height: number },
    props?: Partial<PostprocessingProps>,
    jpegQuality: number = 90,
  ): Promise<JpegBufferRet> {
    const task = Task.create('Render Screenshot', async (ctx) => {
      this.canvas3d!.commit(true);
      return await this.renderer.getImageJpeg(ctx, imageSize, props, jpegQuality);
    });
    return this.runTask(task);
  }

  /** Get the current plugin state */
  async getStateSnapshot() {
    this.canvas3d!.commit(true);
    return await this.managers.snapshot.getStateSnapshot({ params: {} });
  }

  /** Save the current plugin state to a MOLJ file */
  async saveStateSnapshot(outPath: string) {
    const snapshot = await this.getStateSnapshot();
    const snapshot_json = PluginStateSnapshotManager.toJson(this, snapshot, 2);
    await new Promise<void>((resolve) => {
      fs.writeFile(outPath, snapshot_json, () => resolve());
    });
  }
}
