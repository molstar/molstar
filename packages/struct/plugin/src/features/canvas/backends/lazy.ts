/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The graphics backends as lazy loaders (plugin › Canvas › Backends): each says whether the browser has it, its code is
// fetched when a canvas is made with it. One that cannot be fetched fails as one that cannot make a context does: the
// next is tried.

import type { GraphicsBackendDescriptor } from '@molstar/graphics/gl/backend';
import type { CanvasBackend } from '../backend.js';

function lazy(
  id: GraphicsBackendDescriptor['id'],
  isAvailable: () => boolean,
  load: () => Promise<GraphicsBackendDescriptor>,
): GraphicsBackendDescriptor {
  return {
    id,
    isAvailable,
    // the canvas can be gone while the code is on its way: making its context fails as it does then
    create: async (canvas, attribs) => (await load()).create(canvas, attribs),
  };
}

const hasWebGPU = () => typeof navigator !== 'undefined' && !!navigator.gpu;
const has = (name: 'WebGL2RenderingContext' | 'WebGLRenderingContext') => () => typeof globalThis[name] !== 'undefined';
const webgpu = () => import('./webgpu.js').then((m) => m.WebGPU);
const webgl = () => import('./webgl.js').then((m) => m.WebGL);

export const LazyWebGPU: CanvasBackend = {
  id: 'webgpu',
  named: [lazy('webgpu', hasWebGPU, async () => (await webgpu()).named[0])],
  auto: [lazy('webgpu', hasWebGPU, async () => (await webgpu()).auto![0])],
  request: webgpu,
};
export const LazyWebGL: CanvasBackend = {
  id: 'webgl',
  named: [
    lazy('webgl2', has('WebGL2RenderingContext'), async () => (await webgl()).named[0]),
    lazy('webgl', has('WebGLRenderingContext'), async () => (await webgl()).named[1]),
  ],
  request: webgl,
};

/**
 * Both, WebGPU first: a page fetches the one it draws with (WebGPU's too where the browser has it and the device then
 * turns out not to do).
 */
export const AllLazyBackends: readonly CanvasBackend[] = [LazyWebGPU, LazyWebGL];
