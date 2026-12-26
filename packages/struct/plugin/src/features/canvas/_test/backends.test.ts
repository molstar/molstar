/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { AutoWebGPUBackend, WebGPUBackend } from '@molstar/graphics/gl/contexts/webgpu';
import { WebGL2Backend, WebGLBackend } from '@molstar/graphics/gl/contexts/webgl';
import type { StructPluginInternals } from '../../../plugin.js';
import { DefaultStructPluginSpec } from '../../../spec-default.js';
import { FullStructPluginSpec } from '../../../spec-full.js';
import { MinimalStructPluginSpec } from '../../../spec-minimal.js';
import { testStructPlugin } from '../../../testing.js';
import { backendChoices, backendsOf, type CanvasBackend } from '../backend.js';
import { AllBackends } from '../backends/all.js';
import { AllLazyBackends, LazyWebGL, LazyWebGPU } from '../backends/lazy.js';
import { WebGL } from '../backends/webgl.js';
import { WebGPU } from '../backends/webgpu.js';
import { Canvas } from '../index.js';
import { requestViewCode } from '../request.js';
import { standInCanvasHost } from './stand-in.js';

// The canvas's graphics backends (plugin › Canvas › Backends): which a composition may draw with, in what order tried.

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

describe('the choice', () => {
  it('automatic: in the order listed, WebGPU only where it has what WebGL2 has', () => {
    expect(backendsOf(AllBackends)).toEqual([AutoWebGPUBackend, WebGL2Backend, WebGLBackend]);
    expect(backendsOf([WebGL, WebGPU])).toEqual([WebGL2Backend, WebGLBackend, AutoWebGPUBackend]);
  });

  it('one named: it first, whatever it has, then what still draws; never WebGPU for who asks for WebGL', () => {
    expect(backendsOf(AllBackends, 'webgpu')).toEqual([WebGPUBackend, WebGL2Backend, WebGLBackend]);
    expect(backendsOf(AllBackends, 'webgl')).toEqual([WebGL2Backend, WebGLBackend]);
    expect(backendsOf(AllBackends, 'webgl2')).toEqual([WebGL2Backend, WebGLBackend]);
    expect(backendsOf(AllBackends, 'webgl1')).toEqual([WebGLBackend, WebGL2Backend]);
  });

  it('a composition of one: that one, whatever is asked', () => {
    for (const choice of ['auto', 'webgpu', 'webgl', 'webgl2'] as const)
      expect(backendsOf([WebGL], choice)).toEqual([WebGL2Backend, WebGLBackend]);
    expect(backendsOf([WebGPU])).toEqual([WebGPUBackend]);
    expect(backendsOf([WebGPU], 'webgl2')).toEqual([WebGPUBackend]);
  });

  it('the setting offers what is listed', () => {
    expect(backendChoices(AllBackends)).toEqual(['auto', 'webgpu', 'webgl2', 'webgl1']);
    expect(backendChoices([WebGL])).toEqual(['auto', 'webgl2', 'webgl1']);
    expect(backendChoices([WebGPU])).toEqual(['auto', 'webgpu']);
  });
});

describe('the code asked for ahead', () => {
  const backend = (from: CanvasBackend, available: boolean, request = vi.fn(async () => {})) => ({
    ...from,
    named: from.named.map((d) => ({ ...d, isAvailable: () => available })),
    auto: undefined,
    request,
  });

  it('is the backend’s tried first, for the choice and the browser; the others’ is not', () => {
    const asked = (webgpu: boolean, choice?: Parameters<typeof requestViewCode>[1]) => {
      const list = [backend(LazyWebGPU, webgpu), backend(LazyWebGL, true)];
      requestViewCode(list, choice);
      return list.filter((b) => b.request.mock.calls.length).map((b) => b.id);
    };
    expect(asked(true)).toEqual(['webgpu']);
    expect(asked(false)).toEqual(['webgl']);
    expect(asked(true, 'webgl')).toEqual(['webgl']);
    expect(asked(true, 'webgl2')).toEqual(['webgl']);
  });

  it('a failure is not said here, and one in the start has nothing to ask', async () => {
    const failed = backend(
      LazyWebGL,
      true,
      vi.fn(async () => {
        throw new Error('no network');
      }),
    );
    requestViewCode([failed]);
    requestViewCode(AllBackends);
    // an unhandled rejection would fail the run
    await new Promise((r) => setTimeout(r));
    expect(failed.request).toHaveBeenCalledTimes(1);
  });
});

describe('a lazy backend', () => {
  it('says what the backend itself says, before its code is there, and makes what it makes', async () => {
    const pairs = [
      [LazyWebGPU.auto![0], AutoWebGPUBackend],
      [LazyWebGPU.named[0], WebGPUBackend],
      [LazyWebGL.named[0], WebGL2Backend],
      [LazyWebGL.named[1], WebGLBackend],
    ] as const;
    for (const [lazy, here] of pairs) {
      expect(lazy.id).toBe(here.id);
      for (const there of [false, true]) {
        vi.stubGlobal('navigator', there ? { gpu: {} } : {});
        vi.stubGlobal('WebGL2RenderingContext', there ? class {} : undefined);
        vi.stubGlobal('WebGLRenderingContext', there ? class {} : undefined);
        expect(lazy.isAvailable()).toBe(there);
        expect(here.isAvailable()).toBe(there);
      }
      const context = {} as never;
      const create = vi.spyOn(here, 'create').mockResolvedValue(context);
      const [canvas, attribs] = [{} as HTMLCanvasElement, {} as never];
      expect(await lazy.create(canvas, attribs)).toBe(context);
      expect(create).toHaveBeenCalledWith(canvas, attribs);
    }
  });

  it('names no backend’s code but by import()', () => {
    const text = readFileSync(join(import.meta.dirname, '../backends/lazy.ts'), 'utf8');
    expect(text.match(/^import (?!type )/gm)).toBeNull();
  });
});

describe('a composition’s backends', () => {
  async function given(features: ReturnType<typeof MinimalStructPluginSpec>['features']) {
    q = (await testStructPlugin({ features, replace: true })) as StructPluginInternals;
    const { host } = standInCanvasHost();
    const create = vi.spyOn(host, 'create');
    await q.attachCanvas(host);
    await q.settle();
    return create.mock.calls[0][0]?.backends as readonly CanvasBackend[];
  }

  it('reach the canvas host and the settings', async () => {
    expect(await given(FullStructPluginSpec(Canvas.with({ backends: [WebGL] })).features)).toEqual([WebGL]);
    expect(q!.models.canvas.drawn.value!.backends).toEqual(['auto', 'webgl2', 'webgl1']);
  });

  it('the default has both in the start, the minimal both lazy', async () => {
    expect(await given(DefaultStructPluginSpec().features)).toBe(AllBackends);
    await q!.dispose();
    expect(await given(MinimalStructPluginSpec().features)).toBe(AllLazyBackends);
    await q!.dispose();
    expect(await given(FullStructPluginSpec(Canvas.with({ backends: [] })).features)).toBe(AllLazyBackends);
  });
});
