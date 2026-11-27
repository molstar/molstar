/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas on a page (viewer › Ports › Canvas host; plugin › Lifetime): a canvas filling its container, the graphics
// context made on the first of the default backends, resized with the container (sized and drawn at once, only when its
// size changed) and with the device pixel ratio. What
// `plugin.attachCanvas` takes in a browser; the viewer's stage gives it its canvas element (`StructViewerOptions`).

import { State } from '@molstar/core/reactive';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { now } from '@molstar/core/util/now';
import { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import { resizeCanvas } from '@molstar/graphics/canvas3d/util';
import { getDefaultGraphicsBackends } from '@molstar/graphics/gl/backends/default';
import type { CanvasHost } from '@molstar/struct-plugin';

/** A canvas host on a DOM element: the canvas fills `container`. */
export function domCanvasHost(container: HTMLElement): CanvasHost {
  const size = new State<readonly [number, number]>([container.clientWidth, container.clientHeight]);
  return {
    kind: 'dom',
    size: size.asReadonly,
    async create() {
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
          getDefaultGraphicsBackends(),
          { handleResize: resize },
          {},
        );
      } catch (e) {
        canvas.remove();
        throw e;
      }
      try {
        canvas3d = Canvas3D.create(context);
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
