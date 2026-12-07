/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The canvas on a page (viewer › Ports › Canvas host; plugin › Lifetime): a canvas filling its container, the graphics
// context made on the first of the default backends, resized with the container (sized and drawn at once, only when its
// size changed) and with the device pixel ratio. What
// `plugin.attachCanvas` takes in a browser; the viewer's stage gives it its canvas element (`StructViewerOptions`).

import { State } from '@molstar/core/reactive';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { now } from '@molstar/core/util/now';
import { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import { DefaultCanvasEffects } from '@molstar/graphics/canvas3d/effects/default';
import type { CanvasEffect, EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import { DefaultPasses } from '@molstar/graphics/canvas3d/passes/default-passes';
import type { PassRegistry, PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import { resizeCanvas } from '@molstar/graphics/canvas3d/util';
import type { GraphicsBackendDescriptor } from '@molstar/graphics/gl/backend';
import { getDefaultGraphicsBackends } from '@molstar/graphics/gl/backends/default';
import { getDefaultGraphicsBackends as webglBackends } from '@molstar/graphics/gl/backends/webgl';
import { getDefaultGraphicsBackends as webgpuBackends } from '@molstar/graphics/gl/backends/webgpu';
import type { CanvasHost } from '@molstar/struct-plugin';

/**
 * What the page's canvas is made with (viewer › Ports › Canvas host): the device's backend and power preference (the
 * viewer passes the device settings' at attach), v5's major-performance-caveat switch (a host's option), and what it
 * draws: its effects and its context's optional passes, carried from the viewer spec's (`StructViewerSpec.canvas`, the
 * one place a host says them), the built-in ones where left out.
 */
export interface DomCanvasOptions {
  /** `auto` (default): the default backends (WebGPU where it has WebGL2's features, else WebGL2, then WebGL1). */
  readonly backend?: 'auto' | 'webgpu' | 'webgl' | 'webgl2' | 'webgl1';
  /** `default` (the browser's), `high-performance`, `low-power`; default the engine's (`high-performance`). */
  readonly powerPreference?: 'default' | 'high-performance' | 'low-power';
  /** v5's `allowMajorPerformanceCaveat`, inverted: off (default) accepts a slow (software) context. */
  readonly failIfMajorPerformanceCaveat?: boolean;
  /** The canvas's effects (`Canvas3DOptions.effects`): the built-in ones where undefined (`DefaultCanvasEffects`). */
  readonly effects?: EffectList | Iterable<CanvasEffect>;
  /** The context's optional passes (`Canvas3DContext.Attribs.passes`): every one where undefined (`DefaultPasses`). */
  readonly passes?: PassRegistry | PassSet;
}

/** The backends of a choice, in the order tried: one named first, the others after it (a page still draws). */
export function backendsOf(choice: DomCanvasOptions['backend'] = 'auto'): readonly GraphicsBackendDescriptor[] {
  if (choice === 'auto') return getDefaultGraphicsBackends();
  const gl = webglBackends();
  if (choice === 'webgpu') return [...new Set([...webgpuBackends(), ...gl])];
  const named = choice === 'webgl2' ? 'webgl2' : choice === 'webgl1' ? 'webgl' : undefined;
  const first = named ? gl.filter((b) => b.id === named) : gl;
  return [...new Set([...first, ...gl])];
}

/** A canvas host on a DOM element: the canvas fills `container`. */
export function domCanvasHost(container: HTMLElement, options: DomCanvasOptions = {}): CanvasHost {
  const size = new State<readonly [number, number]>([container.clientWidth, container.clientHeight]);
  return {
    kind: 'dom',
    size: size.asReadonly,
    async create(createOptions) {
      const canvas = document.createElement('canvas');
      canvas.style.cssText = 'position: absolute; inset: 0; width: 100%; height: 100%; display: block;';
      container.append(canvas);
      let canvas3d: Canvas3D | undefined;
      // Sizing a canvas clears it: a size it has is not set again, and one it is given is drawn in the same call (the
      // observer's callback runs after layout and before paint), so the cleared canvas is never shown (viewer › Ports ›
      // Canvas host).
      let last = '';
      const resize = () => {
        if (!canvas3d) return;
        // hidden (display: none, not laid out): nothing to size, the last size stays (a zero canvas is refused by some backends)
        if (container.offsetWidth === 0 || container.offsetHeight === 0) return;
        // the device pixels it would be sized to, from the fractional box: a change under a CSS pixel is not skipped
        const rect = container.getBoundingClientRect();
        const scale = window.devicePixelRatio * context.pixelScale;
        const key = `${Math.round(rect.width * scale)}x${Math.round(rect.height * scale)}@${scale}`;
        if (key === last) return;
        last = key;
        resizeCanvas(canvas, container, context.pixelScale);
        context.syncPixelScale();
        size.set([container.clientWidth, container.clientHeight]);
        canvas3d.handleResize();
        canvas3d.tick(now());
      };
      let context: Canvas3DContext;
      try {
        // The context's own manager reads only the graphics layer's internal files (its shaders and lookup data), never
        // a location a person or a file names: those go through the plugin's assets port and its read policy.
        context = await Canvas3DContext.create(
          canvas,
          new DefaultAssetManager(),
          backendsOf(options.backend),
          {
            handleResize: resize,
            // the optional passes: the viewer spec's (`StructViewerSpec.canvas`), else the engine's (its registry's),
            // else every one: without them no multi-sampling, WBOIT or DPOIT transparency, volume pass, clip ghost or
            // illumination
            passes: options.passes ?? createOptions?.passes ?? DefaultPasses,
            ...(options.powerPreference ? { powerPreference: options.powerPreference } : {}),
            ...(options.failIfMajorPerformanceCaveat !== undefined
              ? { failIfMajorPerformanceCaveat: options.failIfMajorPerformanceCaveat }
              : {}),
          },
          {},
        );
      } catch (e) {
        canvas.remove();
        throw e;
      }
      try {
        // the effects: the viewer spec's, else the engine's (its registry's), else the built-in ones: without them the
        // canvas draws no post-processing
        canvas3d = Canvas3D.create(
          context,
          {},
          {},
          {
            effects: options.effects ?? createOptions?.effects ?? DefaultCanvasEffects,
          },
        );
      } catch (e) {
        // made half way: what was made goes with it (the context, the canvas)
        context.dispose();
        canvas.remove();
        throw e;
      }
      const observer = new ResizeObserver(resize);
      observer.observe(container);
      // A change of the device pixel ratio (a window moved to another screen, the page zoomed) resizes nothing in the
      // container: a media query on the current ratio fires once when it changes, then is made again for the new one.
      let ratio: MediaQueryList | undefined;
      const onRatio = () => {
        ratio?.removeEventListener('change', onRatio);
        resize();
        listenRatio();
      };
      const listenRatio = () => {
        ratio = window.matchMedia(`(resolution: ${window.devicePixelRatio}dppx)`);
        ratio.addEventListener('change', onRatio);
      };
      listenRatio();
      resize();
      return {
        canvas3d,
        context,
        dispose() {
          observer.disconnect();
          ratio?.removeEventListener('change', onRatio);
          canvas3d?.dispose();
          context.dispose();
          canvas.remove();
        },
      };
    },
  };
}
