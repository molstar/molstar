/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { PassBuilder } from './pass-builder.js';
import { PickingId } from '@molstar/graphics/geo/geometry/picking';
import { PickType, type Renderer } from '@molstar/graphics/gl/renderer';
import type { Frame } from '@molstar/graphics/gl/renderable';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Renderbuffer } from '@molstar/graphics/gl/renderbuffer';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { TextureReader } from '@molstar/graphics/gl/texture-reader';
import type { Vec3 } from '@molstar/core/math/linear-algebra';
import { isDebugMode, isTimingMode } from '@molstar/core/util/debug';
import { now } from '@molstar/core/util/now';
import { unpackRGBAToDepth, unpackRGBToInt } from '@molstar/core/util/number-packing';
import type { ICamera } from '../camera.js';
import { Viewport } from '../camera/util.js';
import type { Helper } from '../helper/helper.js';
import { createRenderPassAttachments, type RenderPassAttachments } from '@molstar/graphics/gl/render-pass-attachments';
import type { ValueCell } from '@molstar/core/util/value-cell';
import type { StorageBuffer } from '@molstar/graphics/gl/compute';
import {
  createPagedPickResolver,
  type PagedPickObject,
  type PagedPickResolver,
} from '@molstar/graphics/gl/compute/paged-pick';

export type PickData = { id: PickingId; position: Vec3 };

/** Pick data at a target: `undefined` if nothing is there, `'pending'` while its asynchronous read hasn't returned */
export type PickResult = PickData | 'pending' | undefined;

/** Pick data being read: poll it with `tryGet` (e.g. per frame, as hover and clicks do) or await `wait` */
export type AsyncPickData = {
  tryGet: () => PickResult;
  /** the pick data once read, polling `tryGet` per animation frame */
  wait: () => Promise<PickData | undefined>;
};

export function createAsyncPickData(tryGet: AsyncPickData['tryGet']): AsyncPickData {
  return {
    tryGet,
    wait: async () => {
      for (;;) {
        const data = tryGet();
        if (data !== 'pending') return data;
        await new Promise<void>((resolve) =>
          typeof requestAnimationFrame !== 'undefined'
            ? requestAnimationFrame(() => resolve())
            : setTimeout(resolve, 16),
        );
      }
    },
  };
}

export const DefaultPickOptions = {
  pickPadding: 1,
  maxAsyncReadLag: 5,
};
export type PickOptions = typeof DefaultPickOptions & {
  /**
   * the canvas' frame now: a pick drawn again later without one (its render incomplete, its read failed) of the frame
   * then, so it reuses that frame's cull (a GPU cull's lists), not a cull of its own (a merged object's CPU cull builds
   * every member's grid)
   */
  readonly getFrame?: () => Frame;
};

//

export class PickPass {
  /** the helper (a view's `PickHelper`) that drew the targets last: another view's reads them stale */
  lastOwner: object | undefined = undefined;
  private readonly objectPickTarget: RenderTarget;
  private readonly instancePickTarget: RenderTarget;
  private readonly groupPickTarget: RenderTarget;
  private readonly depthPickTarget: RenderTarget;

  /** the four pick textures (multiple render targets) with the depth-stencil */
  private readonly target: RenderPassAttachments;

  private readonly objectPickTexture: Texture;
  private readonly instancePickTexture: Texture;
  private readonly groupPickTexture: Texture;
  private readonly depthPickTexture: Texture;

  private readonly depthRenderbuffer: Renderbuffer;

  private pickWidth: number;
  private pickHeight: number;
  private sizedPickRatio: number;

  constructor(
    private graphics: GraphicsContext,
    private width: number,
    private height: number,
    private pickScale: number,
  ) {
    const pickRatio = pickScale / graphics.pixelRatio;
    this.sizedPickRatio = pickRatio;
    this.pickWidth = Math.ceil(width * pickRatio);
    this.pickHeight = Math.ceil(height * pickRatio);

    const { resources } = graphics;

    if (graphics.capabilities.multipleRenderTargets) {
      this.objectPickTexture = resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.objectPickTexture.define(this.pickWidth, this.pickHeight);

      this.instancePickTexture = resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.instancePickTexture.define(this.pickWidth, this.pickHeight);

      this.groupPickTexture = resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.groupPickTexture.define(this.pickWidth, this.pickHeight);

      this.depthPickTexture = resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.depthPickTexture.define(this.pickWidth, this.pickHeight);

      this.depthRenderbuffer = resources.renderbuffer(
        'depth32f-stencil8',
        'depth-stencil',
        this.pickWidth,
        this.pickHeight,
      );

      this.target = createRenderPassAttachments(
        resources,
        [this.objectPickTexture, this.instancePickTexture, this.groupPickTexture, this.depthPickTexture],
        this.depthRenderbuffer,
      );
    } else {
      this.objectPickTarget = graphics.createRenderTarget(this.pickWidth, this.pickHeight, 'depth-stencil');
      this.instancePickTarget = graphics.createRenderTarget(this.pickWidth, this.pickHeight, 'depth-stencil');
      this.groupPickTarget = graphics.createRenderTarget(this.pickWidth, this.pickHeight, 'depth-stencil');
      this.depthPickTarget = graphics.createRenderTarget(this.pickWidth, this.pickHeight, 'depth-stencil');
    }
  }

  getByteCount() {
    if (this.graphics.capabilities.multipleRenderTargets) {
      return (
        this.objectPickTexture.getByteCount() +
        this.instancePickTexture.getByteCount() +
        this.groupPickTexture.getByteCount() +
        this.depthPickTexture.getByteCount() +
        (this.resolvedInstanceTexture?.getByteCount() ?? 0) +
        (this.copyTexture?.getByteCount() ?? 0) +
        this.depthRenderbuffer.getByteCount()
      );
    } else {
      return (
        this.objectPickTarget.getByteCount() +
        this.instancePickTarget.getByteCount() +
        this.groupPickTarget.getByteCount() +
        this.depthPickTarget.getByteCount()
      );
    }
  }

  dispose() {
    if (this.graphics.capabilities.multipleRenderTargets) {
      this.target.destroy();

      this.objectPickTexture.destroy();
      this.instancePickTexture.destroy();
      this.groupPickTexture.destroy();
      this.depthPickTexture.destroy();
      this.resolvedInstanceTexture?.destroy();
      this.copyTexture?.destroy();
      this.pagedResolver?.destroy();

      this.depthRenderbuffer.destroy();
    } else {
      this.objectPickTarget.destroy();
      this.instancePickTarget.destroy();
      this.groupPickTarget.destroy();
      this.depthPickTarget.destroy();
    }
  }

  /** the pick px per drawing buffer px the pick targets were sized at (`setSize`): a pixel ratio changed since is not
   * read until they follow it, or a pick between reads past them (`interaction.md` §1) */
  get pickRatio() {
    return this.sizedPickRatio;
  }

  setPickScale(pickScale: number) {
    this.pickScale = pickScale;
    this.setSize(this.width, this.height);
  }

  /** a page store's picks resolved (`paged-pick.ts`): its instances' slots their identity, the copy a texture more */
  private pagedResolver: PagedPickResolver | undefined;
  private resolvedInstanceTexture: Texture | undefined;
  private copyTexture: Texture | undefined;
  /** whether the last pick drawn was resolved (`resolvePaged`): its textures five, the instance the resolved one */
  private resolved = false;

  /**
   * The last pick drawn's page store objects' texels resolved (`createPagedPickResolver`: a page store's object picks
   * its composed pose's slot; its record's store index and copy read here, in the pick's submission, before it is
   * read: the next cull rewrites the frame's slots); `getTextures` then five, the copy last. False where a page store's
   * object is drawn but the kernel not ready (compiling): the pick incomplete
   */
  resolvePaged(scene: Scene): boolean {
    this.resolved = false;
    const compute = this.graphics.compute;
    if (!compute || !this.graphics.capabilities.multipleRenderTargets) return true;
    const objects: PagedPickObject[] = [];
    for (const r of scene.primitives.renderables) {
      const v = r.values as unknown as {
        dCulledPaged?: ValueCell<boolean>;
        sCulledData?: ValueCell<StorageBuffer>;
        uObjectId: ValueCell<number>;
      };
      if (!v.dCulledPaged?.ref.value || !v.sCulledData || !r.state.visible || !r.state.pickable) continue;
      objects.push({ objectId: v.uObjectId.ref.value, poses: v.sCulledData.ref.value });
    }
    if (objects.length === 0) return true;
    this.pagedResolver ??= createPagedPickResolver(compute);
    const { resources } = this.graphics;
    if (!this.resolvedInstanceTexture || !this.copyTexture) {
      this.resolvedInstanceTexture = resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.resolvedInstanceTexture.define(this.pickWidth, this.pickHeight);
      this.copyTexture = resources.texture('image-uint8', 'rgba', 'ubyte', 'nearest');
      this.copyTexture.define(this.pickWidth, this.pickHeight);
    }
    const ready = this.pagedResolver.resolve(
      {
        object: this.objectPickTexture,
        instance: this.instancePickTexture,
        outInstance: this.resolvedInstanceTexture,
        outCopy: this.copyTexture,
      },
      { x: 0, y: 0, width: this.pickWidth, height: this.pickHeight },
      objects,
    );
    this.resolved = ready;
    return ready;
  }

  /**
   * The object, instance, group and depth pick textures; resolved (`resolvePaged`) the instance the resolved one and
   * the copy fifth
   */
  getTextures(): Texture[] {
    if (this.graphics.capabilities.multipleRenderTargets) {
      if (this.resolved && this.resolvedInstanceTexture && this.copyTexture) {
        return [
          this.objectPickTexture,
          this.resolvedInstanceTexture,
          this.groupPickTexture,
          this.depthPickTexture,
          this.copyTexture,
        ];
      }
      return [this.objectPickTexture, this.instancePickTexture, this.groupPickTexture, this.depthPickTexture];
    } else {
      return [
        this.objectPickTarget.texture,
        this.instancePickTarget.texture,
        this.groupPickTarget.texture,
        this.depthPickTarget.texture,
      ];
    }
  }

  /** whether the targets are of that size, at the pixel ratio of now */
  isSizedFor(width: number, height: number) {
    return (
      width === this.width &&
      height === this.height &&
      this.pickScale / this.graphics.pixelRatio === this.sizedPickRatio
    );
  }

  setSize(width: number, height: number) {
    this.width = width;
    this.height = height;

    const pickRatio = this.pickScale / this.graphics.pixelRatio;
    this.sizedPickRatio = pickRatio;
    const pickWidth = Math.ceil(this.width * pickRatio);
    const pickHeight = Math.ceil(this.height * pickRatio);

    if (pickWidth !== this.pickWidth || pickHeight !== this.pickHeight) {
      this.pickWidth = pickWidth;
      this.pickHeight = pickHeight;

      if (this.graphics.capabilities.multipleRenderTargets) {
        this.objectPickTexture.define(this.pickWidth, this.pickHeight);
        this.instancePickTexture.define(this.pickWidth, this.pickHeight);
        this.groupPickTexture.define(this.pickWidth, this.pickHeight);
        this.depthPickTexture.define(this.pickWidth, this.pickHeight);
        this.resolvedInstanceTexture?.define(this.pickWidth, this.pickHeight);
        this.copyTexture?.define(this.pickWidth, this.pickHeight);

        this.depthRenderbuffer.setSize(this.pickWidth, this.pickHeight);
      } else {
        this.objectPickTarget.setSize(this.pickWidth, this.pickHeight);
        this.instancePickTarget.setSize(this.pickWidth, this.pickHeight);
        this.groupPickTarget.setSize(this.pickWidth, this.pickHeight);
        this.depthPickTarget.setSize(this.pickWidth, this.pickHeight);
      }
    }
  }

  private renderVariant(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    helper: Helper,
    variant: 'pick' | 'depth',
    pickType: number,
    frame: Frame,
    overlayOcclusion: boolean,
  ) {
    if (b.drawing) {
      renderer.clear(false);
      // the pass is open: the scene's objects are not told the view (the drawn frame's update tells it)
      renderer.update(camera, scene, frame, false);
    }
    const pass = { name: 'pick', variant } as const;
    b.renderer(pass, scene.primitives, () => renderer.renderPick(scene.primitives, camera, variant, pickType));
    // direct volumes are picked where they look solid (their `surfaceOpacity`), a depth they write
    if (this.graphics.capabilities.fragDepth) {
      b.renderer(pass, scene.volumes, () => renderer.renderPick(scene.volumes, camera, variant, pickType));
    }

    const { overlay } = helper;
    // preparing: the objects not pickable now too, a state alone makes one pickable
    if (b.drawing ? overlay.isPicked : overlay.hasObjects) {
      // the overlay is drawn over the scene, so it takes its pixels: the scene's depth is cleared; where it is behind
      // the scene, its occluded alpha decides (the scene's depth of the last draw, see `apply_occlusion`)
      const overlayCamera = b.drawing ? overlay.getCamera(camera, helper.screen.pixelRatio) : camera;
      // the clear's pipeline prepared (a clear inside the pass, WebGPU: a draw)
      b.clear({ depth: 0 }, () => renderer.clearDepth());
      if (b.drawing) renderer.update(overlayCamera, overlay.scene, frame);
      const depth = overlayOcclusion ? overlay.occluderDepth : undefined;
      const occluder = depth
        ? { depth, depthAlpha: overlay.occluderDepthAlpha, near: camera.near, far: camera.far }
        : null;
      // what the scene's depth hides is picked
      b.renderer(pass, overlay.scene, () => {
        const occlusionTest = renderer.occlusionTest;
        renderer.setOcclusionTest(null);
        renderer.renderPick(overlay.scene, overlayCamera, variant, pickType, occluder);
        renderer.setOcclusionTest(occlusionTest);
      });
    }

    // the screen layer last, its depth cleared: a corner widget takes its pixels
    if (helper.screen.isEnabled) {
      b.clear({ depth: 0 }, () => renderer.clearDepth());
      helper.screen.forEach(camera, (screenScene, screenCamera) => {
        if (b.drawing) renderer.update(screenCamera, screenScene, frame);
        b.renderer(pass, screenScene, () => {
          const occlusionTest = renderer.occlusionTest;
          renderer.setOcclusionTest(null);
          renderer.renderPick(screenScene, screenCamera, variant, pickType);
          renderer.setOcclusionTest(occlusionTest);
        });
      });
    }
  }

  /**
   * Draws the pick buffers (`b`, see `PassBuilder`); `overlayOcclusion`: the overlay's occluded parts tested against
   * the scene's opaque depth of the last draw (off for cameras other than the drawn one's, e.g. a ray's)
   */
  render(
    b: PassBuilder,
    renderer: Renderer,
    camera: ICamera,
    scene: Scene,
    helper: Helper,
    frame: Frame,
    overlayOcclusion = true,
  ) {
    const o = overlayOcclusion;
    if (this.graphics.capabilities.multipleRenderTargets) {
      b.begin(this.target, { label: 'pick' });
      this.renderVariant(b, renderer, camera, scene, helper, 'pick', PickType.None, frame, o);
      // if (this.pickWidth < 256) {
      //     printTextureImage(readTexture(this.webgl, this.groupPickTexture, new Uint8Array(this.pickWidth * this.pickHeight * 4)), { scale: 16, id: 'group', pixelated: true, useCanvas: true, flipY: true });
      // }
    } else {
      b.begin(this.objectPickTarget, { label: 'pick object' });
      this.renderVariant(b, renderer, camera, scene, helper, 'pick', PickType.Object, frame, o);

      b.begin(this.instancePickTarget, { label: 'pick instance' });
      this.renderVariant(b, renderer, camera, scene, helper, 'pick', PickType.Instance, frame, o);

      b.begin(this.groupPickTarget, { label: 'pick group' });
      this.renderVariant(b, renderer, camera, scene, helper, 'pick', PickType.Group, frame, o);
      // printTextureImage(readTexture(this.webgl, this.groupPickTarget.texture, new Uint8Array(this.pickWidth * this.pickHeight * 4)), { scale: 16, id: 'group', pixelated: true, useCanvas: true, flipY: true });

      b.begin(this.depthPickTarget, { label: 'pick depth' });
      this.renderVariant(b, renderer, camera, scene, helper, 'depth', PickType.None, frame, o);
    }
  }
}

let AsyncPickingWarningShown = false;

/** Whether `buffers` read asynchronously, otherwise picking falls back to synchronous reads */
export function checkAsyncPickingSupport(buffers: PickBuffers): boolean {
  if (buffers.asynchronous) return true;

  if (isDebugMode && !AsyncPickingWarningShown) {
    console.log('No asynchronous texture reads (WebGL2 required). Falling back to synchronous picking.');
    AsyncPickingWarningShown = true;
  }
  return false;
}

export enum AsyncPickStatus {
  Pending,
  Resolved,
  Failed,
}

const ReadStatus = {
  pending: AsyncPickStatus.Pending,
  resolved: AsyncPickStatus.Resolved,
  failed: AsyncPickStatus.Failed,
} as const;

/** CPU-side copies of the pick targets, read synchronously or asynchronously (see `TextureReader`) */
export class PickBuffers {
  readonly supported = true;

  /** the object, instance, group and depth textures' copies, and a resolved pick's copies' (`resolvePaged`) */
  private readonly arrays: [Uint8Array, Uint8Array, Uint8Array, Uint8Array, Uint8Array] = [
    new Uint8Array(0),
    new Uint8Array(0),
    new Uint8Array(0),
    new Uint8Array(0),
    new Uint8Array(0),
  ];
  /** the textures the last read read: five a resolved pick's */
  private textureCount = 4;
  private viewport = Viewport.create(0, 0, 0, 0);
  private ready = false;
  /** frames the started read has been pending (checks less than a frame apart count once), and the last counted */
  private lag = 0;
  private lagTimestamp = 0;
  /**
   * the lag a read is given up after: `maxAsyncReadLag`, doubled each time one is, so a GPU slower than that has its
   * read in the end (drawn again at a fixed lag, each pick queued behind the last, none ever came back); once one did,
   * twice what it took
   */
  private patience: number;

  /** false if `read` only starts an asynchronous read, whose result `check` reports */
  get synchronous() {
    return this.reader.synchronous;
  }

  /** whether `asyncRead` reads asynchronously */
  get asynchronous() {
    return this.reader.asynchronous;
  }

  setViewport(x: number, y: number, width: number, height: number) {
    Viewport.set(this.viewport, x, y, width, height);
    const size = width * height * 4;
    if (this.arrays[0].length !== size) {
      for (let i = 0; i < 5; ++i) this.arrays[i] = new Uint8Array(size);
    }
    this.reset();
  }

  read() {
    if (!this.reader.synchronous) {
      this.asyncRead();
      return;
    }
    if (isTimingMode) this.graphics.timer.group('PickBuffers.read');
    const { x, y, width, height } = this.viewport;
    const textures = this.pickPass.getTextures();
    this.textureCount = textures.length;
    this.reader.read(textures, x, y, width, height, this.arrays);
    this.ready = true;
    if (isTimingMode) this.graphics.timer.groupEnd('PickBuffers.read');
  }

  asyncRead() {
    if (!this.reader.asynchronous) return;
    if (isTimingMode) this.graphics.timer.group('PickBuffers.asyncRead');
    const { x, y, width, height } = this.viewport;
    const textures = this.pickPass.getTextures();
    this.textureCount = textures.length;
    this.reader.start(textures, x, y, width, height);
    this.ready = false;
    this.lag = 0;
    this.lagTimestamp = now();
    if (isTimingMode) this.graphics.timer.groupEnd('PickBuffers.asyncRead');
  }

  check(): AsyncPickStatus {
    if (this.ready) return AsyncPickStatus.Resolved;
    const status = ReadStatus[this.reader.check(this.arrays)];
    if (status === AsyncPickStatus.Pending) {
      // given up after `patience` frames (a lost read); a click and the hover polling the same read count a frame once
      const t = now();
      if (t - this.lagTimestamp >= 1000 / 60) {
        this.lag += 1;
        this.lagTimestamp = t;
      }
      if (this.lag > this.patience) {
        this.patience *= 2;
        this.reset();
        return AsyncPickStatus.Failed;
      }
    }
    this.ready = status === AsyncPickStatus.Resolved;
    if (this.ready) this.patience = Math.max(this.maxAsyncReadLag, this.lag * 2);
    return status;
  }

  /** the rows are top to bottom */
  private getIdx(x: number, y: number): number {
    return (y * this.viewport.width + x) * 4;
  }

  /** window depth of the camera's GL projections (near 0, far 1), for `cameraUnproject` */
  getDepth(x: number, y: number): number {
    if (!this.ready) return -1;

    const idx = this.getIdx(x, y);
    const b = this.arrays[3];
    // rendered depth is reversed (near 1, far 0)
    return 1 - unpackRGBAToDepth(b[idx], b[idx + 1], b[idx + 2], b[idx + 3]);
  }

  /** An id in 32 bits: rgb its 24 low bits, alpha its top byte (`packPickId`) */
  private getId(x: number, y: number, buffer: Uint8Array) {
    const idx = this.getIdx(x, y);
    return buffer[idx + 3] * 16777216 + unpackRGBToInt(buffer[idx], buffer[idx + 1], buffer[idx + 2]);
  }

  getPickingId(x: number, y: number): PickingId | undefined {
    if (!this.ready) return;
    const [object, instance, group] = this.arrays;

    const objectId = this.getId(x, y, object);
    if (objectId === -1 || objectId === PickingId.Null) return;

    const instanceId = this.getId(x, y, instance);
    if (instanceId === -1 || instanceId === PickingId.Null) return;

    const groupId = this.getId(x, y, group);
    if (groupId === -1) return;

    // a resolved pick's copy plus one (`resolvePaged`), 0 none
    if (this.textureCount > 4) {
      const copy = this.getId(x, y, this.arrays[4]);
      if (copy > 0) return { objectId, instanceId, groupId, copyId: copy - 1 };
    }
    return { objectId, instanceId, groupId };
  }

  reset() {
    this.reader.reset();
    this.ready = false;
    this.lag = 0;
  }

  dispose() {
    this.reader.dispose();
    this.ready = false;
  }

  constructor(
    private graphics: GraphicsContext,
    private pickPass: PickPass,
    private reader: TextureReader,
    public maxAsyncReadLag = DefaultPickOptions.maxAsyncReadLag,
  ) {
    this.patience = maxAsyncReadLag;
  }
}

export function createPickBuffers(
  graphics: GraphicsContext,
  pickPass: PickPass,
  maxAsyncReadLag?: number,
): PickBuffers {
  return new PickBuffers(graphics, pickPass, graphics.createTextureReader(), maxAsyncReadLag);
}
