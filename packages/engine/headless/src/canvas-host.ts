/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// A canvas host, the port a plugin's `attachCanvas` takes: the DOM canvas a viewer mounts, or the headless renderer
// (`headless-canvas-host.ts`). Types only, so a browser bundle that imports them never resolves the native modules.

import type { ReadonlyState } from '@molstar/core/reactive';
import type { AssetManager } from '@molstar/core/util/assets';
import type { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import type { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import type { PassRegistry } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { GraphicsBackendDescriptor } from '@molstar/graphics/gl/backend';
import type { HeadlessScreenshotHelper } from './screenshot.js';

/**
 * A canvas host: what a plugin's `attachCanvas` is given, the DOM canvas a viewer mounts or the headless renderer in
 * Node. It makes the engine's canvas when a view is attached; the view disposes it.
 */
export interface CanvasHost {
  readonly kind: 'dom' | 'headless';
  readonly size: ReadonlyState<readonly [w: number, h: number]>;
  /** Makes the canvas the engine draws on, drawing `options.effects` with `options.passes`. */
  create(options?: CanvasHostCreateOptions): Promise<HostedCanvas>;
}

export interface CanvasHostCreateOptions {
  /**
   * The engine's post-processing effects (`PluginContext.canvas3dEffects`, its registry's): the canvas draws them, kept
   * in step as they change. Where none is given, a host's own default.
   */
  readonly effects?: EffectList;
  /**
   * The optional passes of the canvas's context (`PluginContext.canvas3dPasses`, its registry's: transparency's WBOIT
   * and DPOIT, the volume pass, the clip ghost, illumination, multi-sampling), kept in step as they change. Where none
   * is given, a host's own default.
   */
  readonly passes?: PassRegistry;
  /**
   * The graphics backends a page's canvas may be made with, in the order tried: each by its name (`named`) and as it is
   * tried beside others (`auto`, default `named`). A host with a backend of its own (the headless one) has no use for
   * them; where none is given, a host's own default.
   */
  readonly backends?: readonly {
    readonly id: 'webgpu' | 'webgl';
    readonly named: readonly GraphicsBackendDescriptor[];
    readonly auto?: readonly GraphicsBackendDescriptor[];
  }[];
  /**
   * What the canvas reads the images of its background by, which its props name by address. A plugin gives its own, that
   * judges each read; where none is given, a host's own default.
   */
  readonly assets?: AssetManager;
  /** Told what keeps a canvas that was made from drawing (its element has no height), for the plugin's issues. */
  readonly warn?: (message: string) => void;
}

export interface HostedCanvas {
  readonly canvas3d: Canvas3D;
  readonly context: Canvas3DContext;
  /** The headless renderer, for images (the image path). */
  readonly renderer?: HeadlessScreenshotHelper;
  /**
   * Whether it draws text: the engine's labels need a 2D canvas for their font atlas, which Node has not (a headless
   * view's scale bar is kept off there). Default true.
   */
  readonly text?: boolean;
  dispose(): void;
}
