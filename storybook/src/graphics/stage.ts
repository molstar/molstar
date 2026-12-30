/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A canvas of `@molstar/graphics` in a page, without a plugin: what the Graphics stories share.

import { Vec3 } from '@molstar/core/math/linear-algebra';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { Color } from '@molstar/core/util/color';
import { now } from '@molstar/core/util/now';
import {
  Canvas3D,
  Canvas3DContext,
  DefaultCanvas3DParams,
  type Canvas3DProps,
} from '@molstar/graphics/canvas3d/canvas3d';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import type { ImagePass } from '@molstar/graphics/canvas3d/passes/image';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import { WebGL2Backend } from '@molstar/graphics/gl/contexts/webgl';
import { WebGPUBackend } from '@molstar/graphics/gl/contexts/webgpu';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Representation } from '@molstar/graphics/repr/representation';

export type Backend = 'webgl2' | 'webgpu';
export const Backends: Record<Backend, string> = { webgl2: 'WebGL2', webgpu: 'WebGPU' };

/** What a story shows: made anew for each change of its settings */
export interface Scene {
  objects: Representation.Any[];
  /** over the defaults, the parts not named reset to them */
  props?: Partial<Canvas3DProps>;
  transparency?: Canvas3DContext.Props['transparency'];
  /** where it is seen from, from its middle */
  from?: Vec3;
  /** how much nearer than where the whole of it fits the view */
  zoom?: number;
  /** done with the objects on the canvas (marks) */
  shown?: (canvas3d: Canvas3D) => void;
}

const Off = { name: 'off' as const, params: {} };

/** The props of a plain picture: no effects, no axes, a light background */
const Plain: Partial<Canvas3DProps> = {
  renderer: { ...DefaultCanvas3DParams.renderer, backgroundColor: Color(0xf6f6f4) },
  camera: { ...DefaultCanvas3DParams.camera, helper: { axes: Off, scale: Off }, manualReset: true },
  cameraFog: Off,
  clipGhost: Off,
  dpoitIterations: DefaultCanvas3DParams.dpoitIterations,
  illumination: DefaultCanvas3DParams.illumination,
  marking: DefaultCanvas3DParams.marking,
  postprocessing: {
    ...DefaultCanvas3DParams.postprocessing,
    occlusion: Off,
    shadow: Off,
    outline: Off,
    bloom: Off,
    glowLight: Off,
    dof: Off,
  },
};

export class Stage {
  readonly el = document.createElement('div');
  canvas3d: Canvas3D | undefined;
  private context: Canvas3DContext | undefined;
  private observer: ResizeObserver | undefined;
  private images: ImagePass | undefined;
  private disposed = false;
  private objects: Representation.Any[] = [];

  constructor() {
    this.el.className = 'gs-stage';
  }

  get graphics(): GraphicsContext | undefined {
    return this.canvas3d?.graphics;
  }

  /** Its canvas made, of the size of `el`, which is in the page; false where it was disposed meanwhile */
  async start(backend: Backend, props?: Partial<Canvas3DProps>) {
    const canvas = document.createElement('canvas');
    this.el.replaceChildren(canvas);
    const resize = () => {
      canvas.width = Math.max(1, Math.round(this.el.clientWidth * devicePixelRatio));
      canvas.height = Math.max(1, Math.round(this.el.clientHeight * devicePixelRatio));
      this.canvas3d?.requestResize();
    };
    resize();
    const context = await Canvas3DContext.create(
      canvas,
      new DefaultAssetManager(),
      backend === 'webgpu' ? [WebGPUBackend, WebGL2Backend] : [WebGL2Backend],
      { passes: DefaultPasses },
    );
    if (this.disposed) {
      context.dispose();
      return false;
    }
    this.context = context;
    this.canvas3d = Canvas3D.create(context, { ...Plain, ...props }, {}, { effects: DefaultCanvasEffects });
    this.observer = new ResizeObserver(resize);
    this.observer.observe(this.el);
    return true;
  }

  /** `scene` in place of what is there */
  show(scene: Scene, resetCamera: boolean) {
    const { canvas3d, context } = this;
    if (!canvas3d || !context) {
      for (const o of scene.objects) o.destroy();
      return;
    }
    const before = this.objects;
    this.objects = scene.objects;
    for (const o of before) canvas3d.remove(o);
    for (const o of scene.objects) canvas3d.add(o);
    const { transparency = 'wboit' } = scene;
    if (context.props.transparency !== transparency) context.setProps({ transparency });
    canvas3d.setProps({ ...Plain, ...scene.props });
    canvas3d.commit(true);
    for (const o of before) o.destroy();
    if (resetCamera) {
      const { center, radius } = canvas3d.boundingSphere;
      const { camera } = canvas3d;
      const from = Vec3.normalize(Vec3(), scene.from ?? Vec3.create(0.4, 0.45, 1));
      const position = Vec3.scaleAndAdd(Vec3(), center, from, camera.getTargetDistance(radius) / (scene.zoom ?? 1));
      // the clipping planes about the whole scene, however near it is seen
      const extent = radius * 1.5;
      camera.setState({ position, target: Vec3.clone(center), up: Vec3.unitY, radius: extent, radiusMax: extent }, 0);
    }
    scene.shown?.(canvas3d);
    canvas3d.requestDraw();
  }

  /** What is shown as an image, its effects whole (accumulated, not over frames) */
  async image(width: number, height: number) {
    const canvas3d = this.canvas3d!;
    // a frame of the canvas first: it applies the marks and the camera
    canvas3d.tick(now(), { isSynchronous: true });
    const { props } = canvas3d;
    const { multiSample, postprocessing, marking, clipGhost, illumination, renderer, dpoitIterations } = props;
    const image = {
      multiSample: { ...multiSample, mode: 'on' as const },
      postprocessing,
      marking,
      clipGhost,
      illumination,
      renderer,
      dpoitIterations,
      cameraHelper: props.camera.helper,
    };
    if (this.images) this.images.setProps(image);
    else this.images = canvas3d.getImagePass(image);
    return this.images.getImageData(SyncRuntimeContext, width, height);
  }

  dispose() {
    this.disposed = true;
    this.observer?.disconnect();
    this.canvas3d?.dispose();
    this.context?.dispose();
    this.canvas3d = this.context = this.images = undefined;
    for (const o of this.objects) o.destroy();
    this.objects = [];
  }
}
