/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type {
  GraphicsContext,
  RenderPassTarget,
  RenderTargetDepthStencil,
  RenderTargetFormat,
  RenderTargetType,
} from '@molstar/graphics/gl/context';
import type { Renderbuffer, RenderbufferAttachment, RenderbufferFormat } from '@molstar/graphics/gl/renderbuffer';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import { forEachRenderPassAttachment } from '@molstar/graphics/gl/render-pass-attachments';
import type { Texture, TextureFilter, TextureFormat, TextureKind, TextureType } from '@molstar/graphics/gl/texture';
import { createRenderBuilder, type PassBuilder } from './pass-builder.js';

/** Time without changes or renders before targets are released, see `PassTargets.scheduleRelease` */
export const ReleaseDelayMs = 1000;

/** A texture or renderbuffer of the targets */
export type TargetResource = Texture | Renderbuffer;

/** Calls `add` with the textures and renderbuffers `target` draws into (no allocation: begun every pass) */
function forEachTargetResource(target: RenderPassTarget, add: (resource: TargetResource) => void) {
  if (target === 'drawing-buffer') return;
  forEachRenderPassAttachment('kind' in target ? target : target.attachments, add);
}

/**
 * The render targets of a set of passes (`Passes`, an `ImagePass`), created through it. Their storage is allocated
 * when first drawn into (lazy storage); `releaseUnused` frees the storage of those that neither a plan of the passes
 * for the current props (`createTargetCollector`) nor a frame since the last release drew into, e.g. the targets of
 * a transparency mode or an effect turned off. Data textures (images, lookup tables) are not created through it.
 */
export class PassTargets {
  private readonly textures = new Set<Texture>();
  private readonly renderbuffers = new Set<Renderbuffer>();
  /** the targets render passes began since the last `scheduleRelease` (frames of the current props and scene) */
  private readonly drawn = new Set<TargetResource>();
  private readonly addDrawn = (resource: TargetResource) => this.drawn.add(resource);
  private releaseTimer: ReturnType<typeof setTimeout> | undefined;
  /** the last generation given (`generationOf`) */
  private generation = 0;
  /** a texture's generation: when its storage last changed (resized or released) */
  private readonly generations = new Map<Texture, number>();
  /** the view whose state a target is (`ownedBy`: a `ViewHistory`'s entry), the passes' own where absent */
  private readonly owners = new Map<TargetResource, object>();
  /** the view whose state the targets now created are, see `ownedBy` */
  private owner: object | undefined = undefined;

  constructor(readonly graphics: GraphicsContext) {}

  /**
   * The generation of `texture`'s storage: changed where it was resized or released (on WebGPU a new `GPUTexture`,
   * on WebGL contents lost), 0 where it never was; a holder of its handle reads it again when this differs
   */
  generationOf(texture: Texture): number {
    return this.generations.get(texture) ?? 0;
  }

  /** The newest generation of `resources` (`generationOf`): another once the storage of any of their textures changed */
  newestGenerationOf(resources: Iterable<TargetResource>): number {
    let newest = 0;
    for (const r of resources) newest = Math.max(newest, this.generations.get(r as Texture) ?? 0);
    return newest;
  }

  /**
   * Calls `create`, the targets it creates `owner`'s (a view's state, `ViewHistory.get`): released by a plan of that
   * view only (`releaseUnused`), not of another view sharing the passes, which never draws into them
   */
  ownedBy<T>(owner: object, create: () => T): T {
    const previous = this.owner;
    this.owner = owner;
    try {
      return create();
    } finally {
      this.owner = previous;
    }
  }

  private addTexture(texture: Texture) {
    this.textures.add(texture);
    if (this.owner) this.owners.set(texture, this.owner);
    const { define, releaseStorage, destroy } = texture;
    texture.define = (width, height, depth) => {
      const w = texture.getWidth();
      const h = texture.getHeight();
      const d = texture.getDepth();
      define(width, height, depth);
      if (w !== texture.getWidth() || h !== texture.getHeight() || d !== texture.getDepth()) {
        this.generations.set(texture, ++this.generation);
      }
    };
    texture.releaseStorage = () => {
      // released storage counts as none (WebGL keeps a 1×1 image)
      const bytes = texture.getByteCount();
      releaseStorage();
      if (texture.getByteCount() !== bytes) this.generations.set(texture, ++this.generation);
    };
    const { setType } = texture;
    if (setType) {
      // new storage of another type, as a resize
      texture.setType = (type) => {
        const before = texture.getSource?.().type;
        setType(type);
        if (texture.getSource?.().type !== before) this.generations.set(texture, ++this.generation);
      };
    }
    texture.destroy = () => {
      this.textures.delete(texture);
      this.generations.delete(texture);
      this.owners.delete(texture);
      destroy();
    };
    return texture;
  }

  private addRenderbuffer(renderbuffer: Renderbuffer) {
    this.renderbuffers.add(renderbuffer);
    if (this.owner) this.owners.set(renderbuffer, this.owner);
    const destroy = renderbuffer.destroy;
    renderbuffer.destroy = () => {
      this.renderbuffers.delete(renderbuffer);
      this.owners.delete(renderbuffer);
      destroy();
    };
    return renderbuffer;
  }

  /** See `GraphicsContext.createRenderTarget` */
  createRenderTarget(
    width: number,
    height: number,
    depthStencil?: RenderTargetDepthStencil,
    type?: RenderTargetType,
    filter?: TextureFilter,
    format?: RenderTargetFormat,
  ): RenderTarget {
    const target = this.graphics.createRenderTarget(width, height, depthStencil, type, filter, format);
    this.addTexture(target.texture);
    if (target.depthRenderbuffer) this.addRenderbuffer(target.depthRenderbuffer);
    return target;
  }

  /** See `GraphicsResources.texture`, for textures rendered into (not data) */
  texture(kind: TextureKind, format: TextureFormat, type: TextureType, filter: TextureFilter): Texture {
    return this.addTexture(this.graphics.resources.texture(kind, format, type, filter));
  }

  /** See `GraphicsResources.renderbuffer` */
  renderbuffer(
    format: RenderbufferFormat,
    attachment: RenderbufferAttachment,
    width: number,
    height: number,
  ): Renderbuffer {
    return this.addRenderbuffer(this.graphics.resources.renderbuffer(format, attachment, width, height));
  }

  /** A render builder (`createRenderBuilder`) that records the targets it begins, see `releaseUnused` */
  createRenderBuilder(): PassBuilder {
    return recordTargets(createRenderBuilder(this.graphics), this.addDrawn);
  }

  /**
   * Frees the storage of the targets neither in `used` (what `createTargetCollector` records of a plan of `view`) nor
   * drawn into since the last `scheduleRelease`; they are allocated again when drawn into. Another view's targets
   * (`ownedBy`) are not of the plan: kept
   */
  releaseUnused(used: ReadonlySet<TargetResource>, view?: object) {
    const unused = (resource: TargetResource) => {
      const owner = this.owners.get(resource);
      return (owner === undefined || owner === view) && !used.has(resource) && !this.drawn.has(resource);
    };
    for (const texture of this.textures) if (unused(texture)) texture.releaseStorage();
    for (const renderbuffer of this.renderbuffers) if (unused(renderbuffer)) renderbuffer.releaseStorage();
    this.drawn.clear();
  }

  /** Destroys every target (the passes go, their context stays: a caller's); none can be drawn into after */
  destroyAll() {
    this.cancelRelease();
    // copied: a destroy removes it from the set
    for (const texture of [...this.textures]) texture.destroy();
    for (const renderbuffer of [...this.renderbuffers]) renderbuffer.destroy();
    this.drawn.clear();
  }

  /** Frees the storage of all targets (e.g. an image pass between renders) */
  releaseAll() {
    for (const texture of this.textures.values()) texture.releaseStorage();
    for (const renderbuffer of this.renderbuffers.values()) renderbuffer.releaseStorage();
    this.drawn.clear();
  }

  /**
   * Calls `release` (e.g. `releaseUnused` with a plan's targets) after `delayMs` without another call, so that a
   * sequence of changes or renders releases once, after it
   */
  scheduleRelease(release: () => void, delayMs = ReleaseDelayMs) {
    this.cancelRelease();
    // what frames draw from now on counts, not what they drew before the change
    this.drawn.clear();
    this.releaseTimer = setTimeout(() => {
      this.releaseTimer = undefined;
      release();
    }, delayMs);
  }

  cancelRelease() {
    if (this.releaseTimer === undefined) return;
    clearTimeout(this.releaseTimer);
    this.releaseTimer = undefined;
  }

  /** Bytes of the targets' storage */
  getByteCount() {
    let count = 0;
    for (const texture of this.textures.values()) count += texture.getByteCount();
    for (const renderbuffer of this.renderbuffers.values()) count += renderbuffer.getByteCount();
    return count;
  }
}

/** `b`, with `add` called for the textures and renderbuffers of the targets it begins */
export function recordTargets(b: PassBuilder, add: (resource: TargetResource) => void): PassBuilder {
  return {
    ...b,
    begin: (target, options) => {
      forEachTargetResource(target, add);
      b.begin(target, options);
    },
  };
}

/**
 * Records the targets a plan begins (as `PassTargets.releaseUnused` takes them), without drawing or preparing
 * anything
 */
export function createTargetCollector(): PassBuilder & { readonly used: Set<TargetResource> } {
  const used = new Set<TargetResource>();
  const add = (resource: TargetResource) => used.add(resource);
  return {
    drawing: false,
    used,
    begin: (target) => {
      forEachTargetResource(target, add);
    },
    // the targets' storage is what is collected, of whichever type
    setType: () => {},
    typeOf: (target) => target.getType(),
    renderer: () => {},
    clear: () => {},
    quad: () => {},
    compute: () => {},
  };
}
