/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The canvas on a page (viewer › Ports › Canvas host; plugin › Lifetime): a canvas filling its container, the graphics
// context made on the first of the composition's backends, resized with the container (sized and drawn at once, only when its
// size changed) and with the device pixel ratio. What
// `plugin.attachCanvas` takes in a browser; the viewer's stage gives it its canvas element (`StructViewerOptions`).

import { State } from '@molstar/core/reactive';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import { now } from '@molstar/core/util/now';
import { Canvas3D, Canvas3DContext } from '@molstar/graphics/canvas3d/canvas3d';
import type { CanvasEffect, EffectList } from '@molstar/graphics/canvas3d/effects/effect-list';
import type { PassRegistry, PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import { resizeCanvas } from '@molstar/graphics/canvas3d/util';
import type { CanvasHost } from '@molstar/struct-plugin';
import { type BackendChoice, backendsOf, type CanvasBackend } from '@molstar/struct-plugin/features/canvas/backend';
import { AllLazyBackends } from '@molstar/struct-plugin/features/canvas/backends/lazy';
import { requestViewCode } from '@molstar/struct-plugin/features/canvas/request';
import { sayNoSize } from './canvas-words.js';

/**
 * What the page's canvas is made with (viewer › Ports › Canvas host): the device's backend and power preference (the
 * viewer passes the device settings' at attach), v5's major-performance-caveat switch (a host's option), and what it
 * draws: its effects and its context's optional passes, carried from the viewer spec's (`StructViewerSpec.canvas`, the
 * one place a host says them), the built-in ones where left out.
 */
export interface DomCanvasOptions {
  /** Which of the backends first: `auto` (default) in their order, one named before the others. */
  readonly backend?: BackendChoice;
  /** `default` (the browser's), `high-performance`, `low-power`; default the engine's (`high-performance`). */
  readonly powerPreference?: 'default' | 'high-performance' | 'low-power';
  /** v5's `allowMajorPerformanceCaveat`, inverted: off (default) accepts a slow (software) context. */
  readonly failIfMajorPerformanceCaveat?: boolean;
  /** The canvas's effects (`Canvas3DOptions.effects`): the engine's where undefined, else none. */
  readonly effects?: EffectList | Iterable<CanvasEffect>;
  /** The context's optional passes (`Canvas3DContext.Attribs.passes`): the engine's where undefined, else none. */
  readonly passes?: PassRegistry | PassSet;
}

/** What makes the canvas host for the stage's element (`StructViewerOptions.canvasHost`). */
export interface CanvasHostMaker {
  (element: HTMLElement, device: DomCanvasOptions): CanvasHost;
  /**
   * Asks for the code its canvas will need, called as the viewer starts with the composition's backends and the
   * device's options; nothing waits for it. None: the code is asked for as the canvas is made.
   */
  request?(backends: readonly CanvasBackend[], device: DomCanvasOptions): void;
}

/** The containers given a position, by how many canvases are in each: one leaving never takes it from another. */
const given = new WeakMap<HTMLElement, number>();

/**
 * Makes a container with no position of its own the one its canvas is placed in (else the canvas lies at the corner of
 * the page). Judged once it is in the page, where its style is known. Returns its undoing: the last canvas's takes it off.
 */
function positioned(container: HTMLElement): { check(): void; undo(): void } {
  let judged = false;
  let counted = false;
  return {
    check() {
      if (judged || !container.isConnected) return;
      judged = true;
      const others = given.get(container) ?? 0;
      if (!others) {
        if (getComputedStyle(container).position !== 'static') return;
        container.style.position = 'relative';
      }
      given.set(container, others + 1);
      counted = true;
    },
    undo() {
      if (!counted) return;
      counted = false;
      const left = given.get(container)! - 1;
      given.set(container, left);
      if (!left && container.style.position === 'relative') container.style.position = '';
    },
  };
}

/** A canvas host on a DOM element: the canvas fills `container`, given a position when it has none. */
export function domCanvasHost(container: HTMLElement, options: DomCanvasOptions = {}): CanvasHost {
  const size = new State<readonly [number, number]>([container.clientWidth, container.clientHeight]);
  return {
    kind: 'dom',
    size: size.asReadonly,
    async create(createOptions) {
      const canvas = document.createElement('canvas');
      canvas.style.cssText = 'position: absolute; inset: 0; width: 100%; height: 100%; display: block;';
      const position = positioned(container);
      position.check();
      container.append(canvas);
      const remove = () => {
        canvas.remove();
        position.undo();
      };
      let canvas3d: Canvas3D | undefined;
      // Sizing a canvas clears it: a size it has is not set again, and one it is given is drawn in the same call (the
      // observer's callback runs after layout and before paint), so the cleared canvas is never shown (viewer › Ports ›
      // Canvas host).
      let last = '';
      let isFirst = true;
      const resize = () => {
        if (!canvas3d) return;
        position.check();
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
        // (not as it is made: what it draws and on what background is not told yet)
        if (!isFirst) canvas3d.tick(now());
      };
      let context: Canvas3DContext;
      try {
        // What reads an image the background names by its address: the plugin's, which judges it as who named it
        // (plugin › Security › The canvas's images). A canvas of no plugin reads by itself.
        context = await Canvas3DContext.create(
          canvas,
          createOptions?.assets ?? new DefaultAssetManager(),
          backendsOf(createOptions?.backends ?? AllLazyBackends, options.backend),
          {
            handleResize: resize,
            // the optional passes: the viewer spec's (`StructViewerSpec.canvas`), else the engine's (its registry's: the
            // canvas parts composed), else none
            passes: options.passes ?? createOptions?.passes,
            ...(options.powerPreference ? { powerPreference: options.powerPreference } : {}),
            ...(options.failIfMajorPerformanceCaveat !== undefined
              ? { failIfMajorPerformanceCaveat: options.failIfMajorPerformanceCaveat }
              : {}),
          },
          {},
        );
      } catch (e) {
        remove();
        throw e;
      }
      try {
        // the effects: the viewer spec's, else the engine's (its registry's), else none
        canvas3d = Canvas3D.create(
          context,
          {},
          {},
          {
            effects: options.effects ?? createOptions?.effects,
          },
        );
      } catch (e) {
        // made half way: what was made goes with it (the context, the canvas)
        context.dispose();
        remove();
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
      isFirst = false;
      sayNoSize(container, createOptions?.warn);
      return {
        canvas3d,
        context,
        dispose() {
          observer.disconnect();
          ratio?.removeEventListener('change', onRatio);
          canvas3d?.dispose();
          context.dispose();
          remove();
        },
      };
    },
  };
}

domCanvasHost.request = (backends: readonly CanvasBackend[], options: DomCanvasOptions): void =>
  requestViewCode(backends, options.backend);
