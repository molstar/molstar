/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Jesse Liang <jesse.liang@rcsb.org>
 * @author Sebastian Bittrich <sebastian.bittrich@rcsb.org>
 * @author Ke Ma <mark.ma@rcsb.org>
 * @author Adam Midlik <midlik@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'fs';
import path from 'path';
import type { PNG } from 'pngjs'; // Only import type here, the actual import must be provided by the caller

import {
  Canvas3D,
  Canvas3DContext,
  type Canvas3DProps,
  DefaultCanvas3DParams,
  getPostprocessingParams,
} from '@molstar/graphics/canvas3d/canvas3d';
import type { ImagePass, ImageProps } from '@molstar/graphics/canvas3d/passes/image';
import type { PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { CanvasEffect, EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import type { PassRegistry, PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import { createContext } from '@molstar/graphics/gl/contexts/webgl';
import {
  createWebGPUContext,
  requestWebGPUDevice,
  type WebGPUContext,
  type WebGPUContextOptions,
} from '@molstar/graphics/gl/contexts/webgpu';
import { type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition } from '@molstar/core/util/param-definition';
import type { RuntimeContext } from '@molstar/core/task';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';

/** Encoded JPEG data returned by an injected codec. */
export interface JpegBufferRet {
  width: number;
  height: number;
  data: Buffer;
}

export interface ExternalModules {
  /** for the WebGL backend (the default) */
  gl?: typeof import('gl');
  /** for the WebGPU backend, e.g. Dawn's Node.js bindings (the `webgpu` package) */
  webgpu?: { create(options: string[]): GPU };
  'jpeg-js'?: { encode(image: RawImageData, quality?: number): JpegBufferRet };
  pngjs?: typeof import('pngjs');
}

export type HeadlessScreenshotHelperOptions = {
  /** `webgpu` needs `ExternalModules.webgpu` and `HeadlessScreenshotHelper.create` (devices are requested asynchronously) */
  backend?: 'webgl' | 'webgpu';
  webgl?: WebGLContextAttributes;
  /** of the WebGPU context, e.g. a lower data binding size (`maxDataBindingSize`) */
  webgpu?: Pick<
    WebGPUContextOptions,
    'maxDataBindingSize' | 'drawsInBundles' | 'fragDepthInBundles' | 'viewportOutsideTarget'
  >;
  /**
   * an existing WebGPU context to draw with (`HeadlessScreenshotHelper.create`), its drawing buffer resized to the
   * canvas size: not destroyed with the helper. Several helpers in turn on one device (tests: its pipelines compiled
   * once), not at once (one drawing buffer); `backend` and `webgpu` not read
   */
  graphics?: WebGPUContext;
  /** the canvas's props, `defaultCanvas3DParams` where undefined (an orthographic camera) */
  canvas?: Partial<Canvas3DProps>;
  /** the images' props, `defaultImagePassParams` where undefined; a `marking` given, here or later, stays (`imagePass`) */
  imagePass?: Partial<ImageProps>;
  /** the canvas's effects (`Canvas3DOptions.effects`): the built-in ones where undefined (`DefaultCanvasEffects`) */
  effects?: EffectList | Iterable<CanvasEffect>;
  /** the context's optional passes (`Canvas3DContext.Attribs.passes`): every one where undefined (`DefaultPasses`) */
  passes?: PassRegistry | PassSet;
  /** what the images of a background are read by, which the props name by address: one of its own where undefined */
  assets?: AssetManager;
};

export type RawImageData = {
  data: Uint8ClampedArray;
  width: number;
  height: number;
};

/** The contexts of the headless `Canvas3D`s, see `HeadlessScreenshotHelper.canvas3dContext` */
const HeadlessContexts = new WeakMap<Canvas3D, Canvas3DContext>();

/**
 * `Canvas3D` without canvas and input, rendering with `graphics`; `owned` false: `graphics` given
 * (`HeadlessScreenshotHelperOptions.graphics`), left when the canvas is disposed
 */
function createHeadlessCanvas3D(graphics: GraphicsContext, options?: HeadlessScreenshotHelperOptions, owned = true) {
  const context = Canvas3DContext.fromGraphicsWithoutCanvas(
    graphics,
    options?.assets ?? new DefaultAssetManager(),
    {},
    {
      passes: options?.passes ?? DefaultPasses,
      owned,
    },
  );
  const canvas3d = Canvas3D.create(
    context,
    options?.canvas ?? defaultCanvas3DParams(),
    // it draws what it is asked for and is gone
    { idlePrecompile: false },
    {
      effects: options?.effects ?? DefaultCanvasEffects,
    },
  );
  HeadlessContexts.set(canvas3d, context);
  return canvas3d;
}

/** To render Canvas3D when running in Node.js (without DOM) */
export class HeadlessScreenshotHelper {
  readonly canvas3d: Canvas3D;
  /**
   * Draws the images. They take the canvas's `postprocessing`, and its `marking` unless one is set on the pass
   * (`setProps`, `HeadlessScreenshotHelperOptions.imagePass`)
   */
  readonly imagePass: ImagePass;
  /** the marking of `imagePass` no caller set: its default or the one last taken of the canvas, another is a caller's */
  private takenMarking: ImageProps['marking'] | undefined;

  /** The context of `canvas3d` when the helper made it (losses, `release` and `restore`) */
  get canvas3dContext(): Canvas3DContext | undefined {
    return HeadlessContexts.get(this.canvas3d);
  }

  constructor(
    readonly externalModules: ExternalModules,
    readonly canvasSize: { width: number; height: number },
    canvas3d?: Canvas3D,
    options?: HeadlessScreenshotHelperOptions,
  ) {
    if (canvas3d) {
      this.canvas3d = canvas3d;
    } else {
      if (options?.backend === 'webgpu') {
        throw new Error(`the 'webgpu' backend needs 'HeadlessScreenshotHelper.create'`);
      }
      if (!this.externalModules.gl) throw new Error(`external module 'gl' is required for the 'webgl' backend`);
      const glContext = this.externalModules.gl(
        this.canvasSize.width,
        this.canvasSize.height,
        options?.webgl ?? defaultWebGLAttributes(),
      );
      this.canvas3d = createHeadlessCanvas3D(createContext(glContext), options);
    }

    this.imagePass = this.canvas3d.getImagePass(options?.imagePass ?? defaultImagePassParams());
    this.imagePass.setSize(this.canvasSize.width, this.canvasSize.height);
    if (!options?.imagePass?.marking) this.takenMarking = this.imagePass.props.marking;
  }

  /**
   * Creates the helper with a new graphics context of `options.backend` (default `webgl`); needed for `webgpu`, which
   * requests its device asynchronously
   */
  static async create(
    externalModules: ExternalModules,
    canvasSize: { width: number; height: number },
    options?: HeadlessScreenshotHelperOptions,
  ) {
    if (options?.graphics) {
      options.graphics.setDrawingBufferSize(canvasSize.width, canvasSize.height);
      const canvas3d = createHeadlessCanvas3D(options.graphics, options, false);
      return new HeadlessScreenshotHelper(externalModules, canvasSize, canvas3d, options);
    }
    if (options?.backend !== 'webgpu')
      return new HeadlessScreenshotHelper(externalModules, canvasSize, undefined, options);
    if (!externalModules.webgpu) throw new Error(`external module 'webgpu' is required for the 'webgpu' backend`);
    const gpu = externalModules.webgpu.create([]);
    const device = await requestWebGPUDevice('default', gpu);
    if (!device) throw new Error('no WebGPU adapter available');
    const graphics = createWebGPUContext(device, {
      width: canvasSize.width,
      height: canvasSize.height,
      // also keeps `gpu` alive with the context, collecting it while its device is in use crashes Dawn's Node.js bindings
      requestDevice: () => requestWebGPUDevice('default', gpu),
      ownsDevice: true,
      ...options.webgpu,
    });
    return new HeadlessScreenshotHelper(
      externalModules,
      canvasSize,
      createHeadlessCanvas3D(graphics, options),
      options,
    );
  }

  private async getImageData(runtime: RuntimeContext, width: number, height: number): Promise<RawImageData> {
    // the image pass's one path: whole, or tiled past the render target's limit; rows top to bottom
    const { data } = await this.imagePass.getPixels(runtime, width, height, { release: true });
    // ImageData is not defined in Node.js
    return { data: new Uint8ClampedArray(data.buffer, data.byteOffset, data.byteLength), width, height };
  }

  async getImageRaw(
    runtime: RuntimeContext,
    imageSize?: { width: number; height: number },
    postprocessing?: Partial<PostprocessingProps>,
  ): Promise<RawImageData> {
    const width = imageSize?.width ?? this.canvasSize.width;
    const height = imageSize?.height ?? this.canvasSize.height;
    this.canvas3d.commit(true);
    // what is marked on the canvas is in its image, as in the viewport's screenshot
    if (this.imagePass.props.marking === this.takenMarking) {
      this.takenMarking = { ...this.canvas3d.props.marking };
      this.imagePass.setProps({ marking: this.takenMarking });
    }
    this.imagePass.setProps({
      // the canvas's effects' params: the static ones drop the values of the effects not built in
      postprocessing: ParamDefinition.merge(
        getPostprocessingParams(this.canvas3d.effects),
        this.canvas3d.props.postprocessing,
        postprocessing,
      ) as PostprocessingProps,
    });
    return this.getImageData(runtime, width, height);
  }

  async getImagePng(
    runtime: RuntimeContext,
    imageSize?: { width: number; height: number },
    postprocessing?: Partial<PostprocessingProps>,
  ): Promise<PNG> {
    const imageData = await this.getImageRaw(runtime, imageSize, postprocessing);
    if (!this.externalModules.pngjs) {
      throw new Error(
        "External module 'pngjs' was not provided. If you want to use getImagePng, you must import 'pngjs' and provide it to the HeadlessPluginContext/HeadlessScreenshotHelper constructor.",
      );
    }
    const generatedPng = new this.externalModules.pngjs.PNG({ width: imageData.width, height: imageData.height });
    generatedPng.data = Buffer.from(imageData.data.buffer);
    return generatedPng;
  }

  async getImageJpeg(
    runtime: RuntimeContext,
    imageSize?: { width: number; height: number },
    postprocessing?: Partial<PostprocessingProps>,
    jpegQuality: number = 90,
  ): Promise<JpegBufferRet> {
    const imageData = await this.getImageRaw(runtime, imageSize, postprocessing);
    if (!this.externalModules['jpeg-js']) {
      throw new Error(
        "External module 'jpeg-js' was not provided. If you want to use getImageJpeg, you must import 'jpeg-js' and provide it to the HeadlessPluginContext/HeadlessScreenshotHelper constructor.",
      );
    }
    const generatedJpeg = this.externalModules['jpeg-js'].encode(imageData, jpegQuality);
    return generatedJpeg;
  }

  async saveImage(
    runtime: RuntimeContext,
    outPath: string,
    imageSize?: { width: number; height: number },
    postprocessing?: Partial<PostprocessingProps>,
    format?: 'png' | 'jpeg',
    jpegQuality = 90,
  ) {
    if (!format) {
      const extension = path.extname(outPath).toLowerCase();
      if (extension === '.png') format = 'png';
      else if (extension === '.jpg' || extension === '.jpeg') format = 'jpeg';
      else
        throw new Error(
          `Cannot guess image format from file path '${outPath}'. Specify format explicitly or use path with one of these extensions: .png, .jpg, .jpeg`,
        );
    }
    if (format === 'png') {
      const generatedPng = await this.getImagePng(runtime, imageSize, postprocessing);
      await writePngFile(generatedPng, outPath);
    } else if (format === 'jpeg') {
      const generatedJpeg = await this.getImageJpeg(runtime, imageSize, postprocessing, jpegQuality);
      await writeJpegFile(generatedJpeg, outPath);
    } else {
      throw new Error(`Invalid format: ${format}`);
    }
  }
}

async function writePngFile(png: PNG, outPath: string) {
  await new Promise<void>((resolve) => {
    png.pack().pipe(fs.createWriteStream(outPath)).on('finish', resolve);
  });
}
async function writeJpegFile(jpeg: JpegBufferRet, outPath: string) {
  await new Promise<void>((resolve) => {
    fs.writeFile(outPath, jpeg.data, () => resolve());
  });
}

/**
 * The canvas's props of a headless plugin where none are given. Its camera is orthographic, its field of view 90 degrees,
 * where `DefaultCanvas3DParams`' is perspective: sizes compare across the whole image (`canvas.md §3`). For the viewer's
 * view set `camera.mode` and `camera.fov`
 */
export function defaultCanvas3DParams(): Partial<Canvas3DProps> {
  return {
    camera: {
      mode: 'orthographic',
      helper: {
        axes: { name: 'off', params: {} },
        // a screenshot draws no gizmos: the scale line off beside the axes (its type requires it since v6's scale line)
        scale: { name: 'off', params: {} },
      },
      stereo: {
        name: 'off',
        params: {},
      },
      fov: 90,
      manualReset: false,
    },
    cameraResetDurationMs: 0,
    cameraFog: {
      name: 'on',
      params: {
        intensity: 50,
      },
    },
    renderer: {
      ...DefaultCanvas3DParams.renderer,
      backgroundColor: ColorNames.white,
    },
    postprocessing: {
      ...DefaultCanvas3DParams.postprocessing,
      occlusion: {
        name: 'off',
        params: {},
      },
      outline: {
        name: 'off',
        params: {},
      },
      antialiasing: {
        name: 'fxaa',
        params: {
          edgeThresholdMin: 0.0312,
          edgeThresholdMax: 0.063,
          iterations: 12,
          subpixelQuality: 0.3,
        },
      },
      background: { variant: { name: 'off', params: {} } },
      shadow: { name: 'off', params: {} },
    },
  };
}

export function defaultWebGLAttributes(): WebGLContextAttributes {
  return {
    antialias: true,
    preserveDrawingBuffer: true,
    alpha: true, // the renderer requires an alpha channel
    depth: true, // the renderer requires a depth buffer
    stencil: true, // the renderer requires a stencil buffer
    premultipliedAlpha: true, // the renderer outputs PMA
  };
}

export function defaultImagePassParams(): Partial<ImageProps> {
  return {
    cameraHelper: {
      axes: { name: 'off', params: {} },
      scale: { name: 'off', params: {} },
    },
    multiSample: {
      ...DefaultCanvas3DParams.multiSample,
      mode: 'on',
      sampleLevel: 4,
      reuseOcclusion: false,
    },
  };
}

export const STYLIZED_POSTPROCESSING: Partial<PostprocessingProps> = {
  occlusion: {
    name: 'on' as const,
    params: {
      samples: 32,
      multiScale: { name: 'off', params: {} },
      distance: 32,
      bias: 0.8,
      blurReach: 0.0065,
      blurDepthBias: 0.5,
      resolutionScale: 1,
      color: ColorNames.black,
      transparentThreshold: 0.4,
    },
  },
  outline: {
    name: 'on' as const,
    params: {
      width: 0.001,
      depthGap: 0.044,
      color: ColorNames.black,
      includeTransparent: true,
    },
  },
};
