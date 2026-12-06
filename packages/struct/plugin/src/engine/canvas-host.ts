/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import type { EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import type { PassRegistry } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { ExternalModules, HeadlessScreenshotHelper } from '@molstar/plugin-headless/screenshot';

/**
 * A canvas host (plugin › Ports, `options.canvas`): what `attachCanvas` is given, the DOM canvas the viewer mounts or
 * the headless renderer in Node. It makes the engine's canvas when a view is attached; the view disposes it.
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

export interface HeadlessCanvasHostOptions {
  readonly width?: number;
  readonly height?: number;
  /**
   * The native modules (`gl`; `webgpu` for that backend). Default: `gl` loaded on `create` (the optional peer of
   * `@molstar/plugin-headless`); its absence rejects with the module's install hint.
   */
  readonly modules?: ExternalModules;
  readonly backend?: 'webgl' | 'webgpu';
}

/**
 * The headless renderer as a canvas host, for images in Node: nothing of it is imported until a view is attached, so
 * a plugin that never asks for it never loads `gl`.
 */
export function headlessCanvasHost(options?: HeadlessCanvasHostOptions): CanvasHost {
  const width = options?.width ?? 640;
  const height = options?.height ?? 480;
  return {
    kind: 'headless',
    size: new State<readonly [number, number]>([width, height]).asReadonly,
    async create(createOptions) {
      const [{ HeadlessScreenshotHelper }, { loadNativeModule }] = await Promise.all([
        import('@molstar/plugin-headless/screenshot'),
        import('@molstar/plugin-headless/native'),
      ]);
      const modules: ExternalModules = options?.modules ?? { gl: loadNativeModule('gl') };
      const renderer = await HeadlessScreenshotHelper.create(
        modules,
        { width, height },
        {
          backend: options?.backend ?? 'webgl',
          ...(createOptions?.effects ? { effects: createOptions.effects } : {}),
          ...(createOptions?.passes ? { passes: createOptions.passes } : {}),
        },
      );
      const context = renderer.canvas3dContext!;
      return {
        canvas3d: renderer.canvas3d,
        context,
        renderer,
        // a 2D canvas for the font atlas: a browser's (a headless view in a page), none in Node
        text: typeof OffscreenCanvas !== 'undefined' || typeof document !== 'undefined',
        dispose() {
          renderer.canvas3d.dispose();
          context.dispose();
        },
      };
    },
  };
}
