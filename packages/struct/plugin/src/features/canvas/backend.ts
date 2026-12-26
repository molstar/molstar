/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's graphics backends (plugin › Canvas › Backends): a composition lists those its page may draw with, in the
// order tried, each from the start (`backends/webgpu.ts`, `backends/webgl.ts`) or lazy (`backends/lazy.ts`). The types
// and the choice only: no backend's code is reached here.

import type { GraphicsBackendDescriptor } from '@molstar/graphics/gl/backend';

/** What a person may choose, by the composition's backends: `webgl` is a host's alone (WebGL2, else WebGL1). */
export type BackendChoice = 'auto' | 'webgpu' | 'webgl' | 'webgl2' | 'webgl1';

export interface CanvasBackend {
  readonly id: 'webgpu' | 'webgl';
  /** What it is tried as when asked for by its name, or as the only one there is. */
  readonly named: readonly GraphicsBackendDescriptor[];
  /** What it is tried as beside others (WebGPU steps back where WebGL has more features); default `named`. */
  readonly auto?: readonly GraphicsBackendDescriptor[];
  /** A lazy one's: asks for its code ahead of a canvas (`requestViewCode`). */
  readonly request?: () => Promise<unknown>;
}

/**
 * The descriptors of a choice, in the order tried: one named first, then what else there is so a page still draws (not
 * WebGPU after WebGL: who asks for WebGL avoids it).
 */
export function backendsOf(
  backends: readonly CanvasBackend[],
  choice: BackendChoice = 'auto',
): readonly GraphicsBackendDescriptor[] {
  const all = backends.length === 1 ? backends[0].named : backends.flatMap((b) => b.auto ?? b.named);
  if (choice === 'auto') return all;
  const asked = backends.find((b) => b.id === (choice === 'webgpu' ? 'webgpu' : 'webgl'))?.named ?? [];
  if (choice === 'webgpu' || !asked.length) return [...asked, ...all.filter((d) => !asked.some((a) => a.id === d.id))];
  const version = choice === 'webgl1' ? 'webgl' : 'webgl2';
  return [...asked.filter((d) => d.id === version), ...asked.filter((d) => d.id !== version)];
}

/** What the device's Backend setting offers: automatic and each backend listed. */
export function backendChoices(backends: readonly CanvasBackend[]): readonly BackendChoice[] {
  const of = (id: CanvasBackend['id']): readonly BackendChoice[] =>
    id === 'webgpu' ? ['webgpu'] : ['webgl2', 'webgl1'];
  return ['auto', ...new Set(backends.flatMap((b) => of(b.id)))];
}
