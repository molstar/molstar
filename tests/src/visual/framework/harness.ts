/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  type Canvas3DProps,
  DefaultCanvas3DParams,
  getCanvas3DParams,
  type PartialCanvas3DProps,
} from '@molstar/graphics/canvas3d/canvas3d';
import { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { BoundaryHelper } from '@molstar/core/math/geometry/boundary-helper';
import type { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Representation } from '@molstar/graphics/repr/representation';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import type { CameraHelperProps } from '@molstar/graphics/canvas3d/helper/camera-helper';
import type { GraphicsRenderObject } from '@molstar/graphics/gl/render-object';
import { type WebGPUContext, WebGPUUnsupportedError } from '@molstar/graphics/gl/contexts/webgpu';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { TextureUsage } from '@molstar/graphics/gl/webgpu/constants';
import { type BackendInstance, CanvasEffects } from './backend.js';
import { DefaultTestSize, type SceneContext, type VisualTestCase } from './test-case.js';
import { isWebGLContext } from '@molstar/graphics/gl/contexts/webgl';

/** Deterministic baseline; tests opt into effects explicitly */
export const BaseCanvasProps: PartialCanvas3DProps = {
  camera: {
    mode: 'perspective',
    fov: 45,
    helper: { axes: { name: 'off', params: {} }, scale: { name: 'off', params: {} } },
    stereo: { name: 'off', params: {} },
    manualReset: true,
  },
  cameraFog: { name: 'off', params: {} },
  transparentBackground: false,
  multiSample: { mode: 'off' },
  postprocessing: {
    enabled: true,
    occlusion: { name: 'off', params: {} },
    shadow: { name: 'off', params: {} },
    outline: { name: 'off', params: {} },
    dof: { name: 'off', params: {} },
    antialiasing: { name: 'off', params: {} },
    sharpening: { name: 'off', params: {} },
    background: { variant: { name: 'off', params: {} } },
    bloom: { name: 'off', params: {} },
  },
  // targetFps 0 makes the tracing quality adaptation independent of frame timing
  illumination: { enabled: false, targetFps: 0 },
  hiZ: { enabled: false },
  renderer: {
    backgroundColor: Color(0xffffff),
    enableAnimation: false,
  },
};

/** The canvas params with the post-processing of the effects the canvases list, those outside graphics among them */
const CanvasParams = getCanvas3DParams(new EffectList(CanvasEffects));

export function getTestCanvasProps(test: VisualTestCase): Canvas3DProps {
  const base = PD.merge(CanvasParams, DefaultCanvas3DParams, BaseCanvasProps);
  const merged = PD.merge(CanvasParams, base, test.canvasProps ?? {});
  // fills params of mapped values that were switched without giving all params
  return PD.normalizeParams(CanvasParams, merged, 'all');
}

export interface RenderOutput {
  image: ImageData;
  errors: string[];
  warnings: string[];
  timeMs: number;
  /** Loaded from the reference profile's own run, not rendered (see `RunOptions.sharedReferencesUrl`) */
  shared?: boolean;
}

function captureConsole() {
  const errors: string[] = [];
  const warnings: string[] = [];
  const { error, warn, log } = console;
  console.error = (...args: any[]) => {
    errors.push(args.map(String).join(' '));
    error.apply(console, args);
  };
  console.warn = (...args: any[]) => {
    warnings.push(args.map(String).join(' '));
    warn.apply(console, args);
  };
  // in debug mode, `checkError` consumes GL errors and only logs them
  console.log = (...args: any[]) => {
    const message = args.map(String).join(' ');
    if (message.startsWith('WebGL error:')) errors.push(message);
    log.apply(console, args);
  };
  return {
    errors,
    warnings,
    restore: () => {
      console.error = error;
      console.warn = warn;
      console.log = log;
    },
  };
}

/** `Canvas3D.boundingSphereVisible` is only recalculated on camera reset, which `manualReset` disables */
function getSceneBoundingSphere(renderObjects: readonly GraphicsRenderObject[]) {
  const helper = new BoundaryHelper('98');
  const spheres = renderObjects
    .filter((ro) => ro.state.visible && ro.values.drawCount.ref.value > 0)
    .map((ro) => ro.values.boundingSphere.ref.value)
    .filter((s) => s.radius > 0);
  for (const s of spheres) helper.includeSphere(s);
  helper.finishedIncludeStep();
  for (const s of spheres) helper.radiusSphere(s);
  return helper.getSphere();
}

function fitCamera(
  camera: Camera,
  renderObjects: readonly GraphicsRenderObject[],
  test: VisualTestCase,
  bounds: Sphere3D | undefined,
) {
  const { center, radius } = bounds ?? getSceneBoundingSphere(renderObjects);
  const r = Math.max(radius, 0.01);
  const view = test.view ?? {};

  const direction = Vec3.normalize(Vec3(), Vec3.create(...(view.direction ?? [0, 0, -1])));
  const distance = camera.getTargetDistance(r / (view.zoom ?? 1));
  const position = Vec3.scaleAndAdd(Vec3(), center, direction, -distance);

  camera.setState(
    {
      target: Vec3.clone(center),
      position,
      up: Vec3.create(...(view.up ?? [0, 1, 0])),
      radius: r,
      radiusMax: r,
      ...test.camera,
    },
    0,
  );
}

/** Scene context of non-WebGL backends: cases that build GPU data with the WebGL context are not supported */
function getSceneContext(instance: BackendInstance): SceneContext {
  const { context, canvas3d } = instance;
  if (isWebGLContext(context.graphics)) return { graphics: context.graphics, webgl: context.graphics, canvas3d };
  return {
    graphics: context.graphics,
    get webgl(): never {
      throw new WebGPUUnsupportedError('cases using the WebGL context');
    },
    canvas3d,
  };
}

/** The image of `canvas` (its drawing buffer, or the current texture of a WebGPU canvas) */
function readCanvas(canvas: HTMLCanvasElement): ImageData {
  const copy = document.createElement('canvas');
  copy.width = canvas.width;
  copy.height = canvas.height;
  const ctx = copy.getContext('2d')!;
  ctx.drawImage(canvas, 0, 0);
  return ctx.getImageData(0, 0, copy.width, copy.height);
}

/**
 * A texture as a host would make it, on the context or device, wrapped (`GraphicsContext.wrapTarget`): on WebGL the
 * texture binding it changes restored (the context's cached state stays true)
 */
function createOutsideTarget(graphics: GraphicsContext, width: number, height: number) {
  if (isWebGLContext(graphics)) {
    const { gl } = graphics;
    const previous = gl.getParameter(gl.TEXTURE_BINDING_2D) as WebGLTexture | null;
    const texture = gl.createTexture()!;
    gl.bindTexture(gl.TEXTURE_2D, texture);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, width, height, 0, gl.RGBA, gl.UNSIGNED_BYTE, null);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    gl.bindTexture(gl.TEXTURE_2D, previous);
    const target = graphics.wrapTarget({ color: texture, width, height });
    return {
      target,
      destroy: () => {
        target.destroy();
        gl.deleteTexture(texture);
      },
    };
  }
  const texture = (graphics as WebGPUContext).device.createTexture({
    size: [width, height],
    format: 'rgba8unorm',
    usage: TextureUsage.RENDER_ATTACHMENT | TextureUsage.COPY_SRC,
  });
  const target = graphics.wrapTarget({ color: texture });
  return {
    target,
    destroy: () => {
      target.destroy();
      texture.destroy();
    },
  };
}

/** The frame drawn into a texture from outside against the canvas's: bytes more than a level apart */
function compareOutput(canvas: ImageData, output: ImageData): string[] {
  let differ = 0;
  let max = 0;
  for (let i = 0; i < canvas.data.length; ++i) {
    const d = Math.abs(canvas.data[i] - output.data[i]);
    if (d > 1) differ += 1;
    if (d > max) max = d;
  }
  return differ ? [`drawn into a texture from outside: ${differ} bytes off the canvas's, by ${max} at most`] : [];
}

/** the error of a release whose context was not restored (`releaseAndRestore`) */
const NotRestored = 'not restored';

/**
 * Releases the context of `instance` and restores it (`Canvas3DContext.release`, `restore`): the release is reported
 * as a loss and not restored on its own, the restore gives a new live context that Canvas3D rebuilds the scene on
 */
async function releaseAndRestore(instance: BackendInstance): Promise<string[]> {
  const { context, canvas3d } = instance;
  const released = context.graphics;
  const objectCount = canvas3d.getRenderObjects().length;
  const lost = new Promise<void>((resolve) => {
    const sub = context.contextLost!.subscribe(() => {
      sub.unsubscribe();
      resolve();
    });
  });
  if (!context.release?.()) return ['release refused'];
  await lost;
  const errors: string[] = [];
  if (!context.isReleased) errors.push('not released once the loss was reported');
  await new Promise((resolve) => setTimeout(resolve, 100));
  if (context.graphics !== released || !released.isContextLost) errors.push('restored without restore');
  // a busy GPU process may hand out the new device late: a released context stays released, restored once more
  if (!(await context.restore!()) && !(await context.restore!())) return [...errors, NotRestored];
  if (context.graphics === released || context.graphics.isContextLost) errors.push('no new live context');
  // the representations update on the new context asynchronously, then are added again: committed here, as no render
  // loop runs to commit them (the scene lists them only once committed; a GPU surface's come after its compute)
  const deadline = performance.now() + 10_000;
  while (canvas3d.getRenderObjects().length < objectCount && performance.now() < deadline) {
    await new Promise((resolve) => setTimeout(resolve, 10));
    canvas3d.commit(true);
  }
  canvas3d.commit(true);
  if (canvas3d.getRenderObjects().length < objectCount) errors.push('scene not rebuilt on the restored context');
  await context.graphics.resources.pending.whenReady();
  return errors;
}

/** How a case renders besides its own props */
export interface RenderOptions {
  /**
   * The renderer's draw lists on (`RendererProps.drawLists`), the case rendered three times and the last captured: the
   * first may skip draws while pipelines compile, the second records, the third replays
   */
  readonly drawLists?: boolean;
}

export async function renderTest(
  instance: BackendInstance,
  test: VisualTestCase,
  options: RenderOptions = {},
): Promise<RenderOutput> {
  const { canvas, context, canvas3d, imagePass } = instance;
  const { width, height } = test.size ?? DefaultTestSize;
  const start = performance.now();

  if (canvas.width !== width || canvas.height !== height) {
    canvas.width = width;
    canvas.height = height;
    canvas.style.width = `${width}px`;
    canvas.style.height = `${height}px`;
    canvas3d.handleResize();
  }

  context.setProps({
    transparency: test.contextProps?.transparency ?? 'blended',
    displayRange: test.contextProps?.displayRange ?? 'standard',
  });
  // the case's time 0 (the renderer's `uTime`, of the animations): a capture without a tick of its own (the image pass)
  // would draw at the time the last case's tick left, another on each page (a WebGPU case's reference a webgl2 page's)
  const t0 = now();
  canvas3d.resetTime(t0);
  // the camera's world scale (XR's) unscaled: a case's interaction may leave it set (a scaled camera's picks and culling
  // in the scaled world), the cases of a page share the canvas
  canvas3d.camera.scale = 1;
  canvas3d.tick(t0, { manualDraw: true });

  const p = getTestCanvasProps(test);
  p.renderer = { ...p.renderer, drawLists: !!options.drawLists };
  const repeats = options.drawLists ? 2 : (test.imagePassRepeats ?? 0);
  canvas3d.setProps({
    camera: p.camera,
    cameraFog: p.cameraFog,
    cameraClipping: p.cameraClipping,
    transparentBackground: p.transparentBackground,
    dpoitIterations: p.dpoitIterations,
    multiSample: p.multiSample,
    postprocessing: p.postprocessing,
    marking: p.marking,
    clipGhost: p.clipGhost,
    illumination: p.illumination,
    hiZ: p.hiZ,
    renderer: p.renderer,
    viewport: p.viewport,
  });

  instance.takeErrors();
  const log = captureConsole();
  let reprs: Representation.Any[] = [];
  try {
    const sceneContext = getSceneContext(instance);
    reprs = await test.scene(sceneContext);
    for (const r of reprs) canvas3d.add(r);
    canvas3d.commit(true);
    fitCamera(canvas3d.camera, canvas3d.getRenderObjects(), test, await test.bounds?.());
    let interactErrors: string[] = [];
    if (test.interact) {
      // a frame updates the camera to the fitted view, as picking and projecting expect
      await context.graphics.resources.pending.whenReady();
      canvas3d.requestDraw();
      canvas3d.tick(now(), { isSynchronous: true });
      interactErrors = await test.interact(sceneContext, reprs);
      // marks (`canvas3d.mark`) are applied with the next frame
      canvas3d.requestDraw();
      canvas3d.tick(now(), { isSynchronous: true });
    }

    for (let i = 0; i < (test.frames ?? 0); ++i) {
      canvas3d.requestDraw();
      canvas3d.tick(now(), { isSynchronous: true });
      await context.graphics.waitForGpuCommandsComplete();
    }

    const releaseErrors = test.releaseContext ? await releaseAndRestore(instance) : [];
    // capturing would read from the released context: its error instead of the read's
    if (releaseErrors.includes(NotRestored)) throw new Error(releaseErrors.join('; '));

    if (test.capture === 'canvas' || test.capture === 'output') {
      // each frame drawn after one with the camera turned (`cameraMotion`), 16 ms before it: every repeat (draw
      // lists) and the output's frames blurred as the first
      const primeMotion = async (): Promise<now.Timestamp | undefined> => {
        if (!test.cameraMotion) return undefined;
        const camera = canvas3d.camera;
        const { position, target, up } = camera.getSnapshot();
        const turn = Mat4.fromRotation(Mat4(), test.cameraMotion.turn, up);
        const offset = Vec3.transformMat4(Vec3(), Vec3.sub(Vec3(), position, target), turn);
        camera.setState({ position: Vec3.add(Vec3(), target, offset) }, 0);
        await context.graphics.resources.pending.whenReady();
        canvas3d.requestDraw();
        const t = now();
        canvas3d.tick(t, { isSynchronous: true });
        await context.graphics.waitForGpuCommandsComplete();
        camera.setState({ position: Vec3.clone(position) }, 0);
        return (t + 16) as now.Timestamp;
      };
      const drawFrame = async () => {
        for (let i = 0; i <= repeats; ++i) {
          const frameTime = await primeMotion();
          await context.graphics.resources.pending.whenReady();
          canvas3d.requestDraw();
          canvas3d.tick(frameTime ?? now(), { isSynchronous: true });
          if (i < repeats) await context.graphics.waitForGpuCommandsComplete();
        }
      };
      await drawFrame();
      // in the task of the frame: a WebGPU canvas keeps its image only until it is presented; what the task recorded
      // submitted first (WebGPU submits it in a microtask, after this read: a multi-sampled frame read blank)
      context.graphics.flush();
      let image = readCanvas(canvas);
      await context.graphics.waitForGpuCommandsComplete();
      const outputErrors: string[] = [];
      if (test.capture === 'output') {
        const outside = createOutsideTarget(context.graphics, canvas.width, canvas.height);
        try {
          canvas3d.setOutput(outside.target);
          // the pipelines of the output's format (WebGPU: the canvas's may differ), as frames into it draw them
          await canvas3d.prepare();
          await drawFrame();
          const bytes = await context.graphics.readRenderTarget(outside.target, 0, 0, canvas.width, canvas.height);
          const output = new ImageData(new Uint8ClampedArray(bytes), canvas.width, canvas.height);
          outputErrors.push(...compareOutput(image, output));
          image = output;
        } finally {
          canvas3d.setOutput('drawing-buffer');
          outside.destroy();
        }
      }
      return {
        image,
        errors: [
          ...interactErrors,
          ...releaseErrors,
          ...outputErrors,
          ...instance.takeErrors(),
          ...log.errors,
          ...(test.checkImage?.(image) ?? []),
        ],
        warnings: log.warnings,
        timeMs: performance.now() - start,
      };
    }

    imagePass.setProps({
      transparentBackground: p.transparentBackground,
      dpoitIterations: p.dpoitIterations,
      multiSample: p.multiSample,
      postprocessing: p.postprocessing,
      marking: p.marking,
      clipGhost: p.clipGhost,
      illumination: p.illumination,
      renderer: p.renderer,
      // the corner axes as the canvas has them: off but where a case asks for them (`canvasProps.camera.helper`)
      cameraHelper: p.camera.helper as CameraHelperProps,
      // the overlay cases' representations (`cases/overlay.ts`)
      overlay: true,
      guardBand: test.guardBand ?? { name: 'off', params: {} },
    });
    // no `updateBackground`: the render waits for the background images itself (pending work)

    const scale = test.imageScale ?? 1;
    const [imageWidth, imageHeight] = [Math.round(width * scale), Math.round(height * scale)];
    for (let i = 0; i < repeats; ++i) {
      await imagePass.getImageData(SyncRuntimeContext, imageWidth, imageHeight);
      await context.graphics.resources.pending.whenReady();
    }
    const { drawLists } = context.graphics.stats;
    const replayed = drawLists.replayed;
    const image = await imagePass.getImageData(SyncRuntimeContext, imageWidth, imageHeight);
    await context.graphics.waitForGpuCommandsComplete();
    if (test.tiled) {
      // a copy: an image's bytes are the pass's read buffer, which the next image reads into
      const whole = new ImageData(new Uint8ClampedArray(image.data), image.width, image.height);
      const tiled = await imagePass.getImageData(SyncRuntimeContext, imageWidth, imageHeight, undefined, test.tiled);
      await context.graphics.waitForGpuCommandsComplete();
      log.errors.push(...tiledImageErrors(whole, tiled, test.tiled));
      image.data.set(whole.data);
    }
    if (options.drawLists && drawLists.replayed === replayed)
      log.warnings.push('draw lists: the captured frame replayed nothing');

    return {
      image,
      errors: [
        ...interactErrors,
        ...releaseErrors,
        ...instance.takeErrors(),
        ...log.errors,
        ...(test.checkImage?.(image) ?? []),
      ],
      warnings: log.warnings,
      timeMs: performance.now() - start,
    };
  } finally {
    log.restore();
    for (const r of reprs) {
      canvas3d.remove(r);
      r.destroy();
    }
    canvas3d.commit(true);
  }
}

/**
 * Where a tiled image is not the whole one (`VisualTestCase.tiled`): more than 0.1% of the pixels (`limits.pixels`) off
 * by more than one level in a channel (a silhouette's coverage flips under a tile's projection: a few), or a seam (more
 * than 4 of them, `limits.line`, on one row or column: a tile's edge)
 */
export function tiledImageErrors(
  whole: ImageData,
  tiled: ImageData,
  limits: { readonly pixels?: number; readonly line?: number } = {},
): string[] {
  const { width, height } = whole;
  const a = whole.data;
  const b = tiled.data;
  const rows = new Uint32Array(height);
  const cols = new Uint32Array(width);
  let pixels = 0;
  let max = 0;
  for (let y = 0; y < height; ++y) {
    for (let x = 0; x < width; ++x) {
      const o = (y * width + x) * 4;
      let d = 0;
      for (let c = 0; c < 4; ++c) d = Math.max(d, Math.abs(a[o + c] - b[o + c]));
      max = Math.max(max, d);
      if (d > 1) {
        ++pixels;
        ++rows[y];
        ++cols[x];
      }
    }
  }
  const line = Math.max(0, ...rows, ...cols);
  const errors: string[] = [];
  if (pixels > width * height * (limits.pixels ?? 0.001))
    errors.push(`tiled: ${pixels} pixels more than a level off the whole image (max ${max})`);
  if (line > (limits.line ?? 4)) errors.push(`tiled: a seam, ${line} pixels off on one row or column`);
  return errors;
}
