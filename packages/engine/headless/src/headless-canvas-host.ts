/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The headless renderer as a canvas host, for images in Node (`canvas-host.ts`'s port): `gl` (or `webgpu`) loaded only
// when a view is attached.

import { State } from '@molstar/core/reactive';
import type { CanvasHost } from './canvas-host.js';
import type { ExternalModules } from './screenshot.js';

export interface HeadlessCanvasHostOptions {
  readonly width?: number;
  readonly height?: number;
  /**
   * The native modules (`gl`; `webgpu` for that backend). Default: `gl` loaded on `create` (the optional peer of
   * `@molstar/engine-headless`); its absence rejects with the module's install hint.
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
        import('./screenshot.js'),
        import('./native.js'),
      ]);
      const modules: ExternalModules = options?.modules ?? { gl: loadNativeModule('gl') };
      const renderer = await HeadlessScreenshotHelper.create(
        modules,
        { width, height },
        {
          backend: options?.backend ?? 'webgl',
          ...(createOptions?.effects ? { effects: createOptions.effects } : {}),
          ...(createOptions?.assets ? { assets: createOptions.assets } : {}),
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
