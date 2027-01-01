/**
 * Copyright (c) 2021-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import type { PipelineRequest } from '../context.js';
import { createRenderObject } from '../render-object.js';
import { RenderState } from '../render-state.js';
import { selectCompiled } from '../renderable/direct-volume.js';
import { getDirectVolumeLevelCount, getDirectVolumeLevelDim } from '../renderable/direct-volume-levels.js';
import { createContext } from '../webgl/context.js';
import { Scene } from '../scene.js';
import { GraphicsRenderVariants } from '../render-item.js';
import { getGLContext, tryGetGLContext } from './gl.js';
import { createGl } from './gl.shim.js';
import { setDebugMode } from '@molstar/core/util/debug';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Clip } from '@molstar/core/util/clip';
import { DirectVolume } from '@molstar/graphics/geo/geometry/direct-volume/direct-volume';

export function createDirectVolume(
  renderMode: PD.Values<DirectVolume.Params>['renderMode'] = 'composite',
  clipped = false,
) {
  const directVolume = DirectVolume.createEmpty();
  const props = { ...PD.getDefaultValues(DirectVolume.Params), renderMode };
  // a clip plane: the pixel clipping of the ray marcher
  if (clipped) props.clip = { variant: 'pixel', objects: [Clip.Params.objects.ctor()] };
  const values = DirectVolume.Utils.createValuesSimple(directVolume, props, ColorNames.orange, 1);
  const state = DirectVolume.Utils.createRenderableState(props);
  return createRenderObject('direct-volume', values, state, -1);
}

describe('direct-volume', () => {
  const ctx = tryGetGLContext(32, 32);

  for (const renderMode of ['composite', 'maximum', 'attenuated', 'additive'] as const) {
    for (const clipped of [false, true]) {
      (ctx ? it : it.skip)(`basic (${renderMode}${clipped ? ', clipped' : ''})`, { tags: ['medium'] }, async () => {
        const ctx = getGLContext(32, 32);
        const scene = Scene.create(ctx);
        const directVolume = createDirectVolume(renderMode, clipped);
        scene.add(directVolume);
        setDebugMode(true);
        expect(() => scene.commit()).not.toThrow();
        // programs link on first use: link each variant, so that a shader error throws (debug mode)
        for (const r of scene.renderables) for (const v of GraphicsRenderVariants) r.getProgram(v).finalize(true);
        setDebugMode(false);
        ctx.destroy();
      });
    }
  }
});

describe('the sizes of the levels of a direct volume', () => {
  it('halve evenly, a texel for two cells at most', () => {
    const dims = [
      [256, 256, 256],
      [300, 300, 300],
      [66, 48, 41],
      [256, 256, 4],
      [1000, 37, 1],
      [33, 2, 3],
    ];
    for (const [x, y, z] of dims) {
      const dim = Vec3.create(x, y, z);
      const count = getDirectVolumeLevelCount(dim);
      const size = getDirectVolumeLevelDim(dim, count);
      for (let a = 0; a < 3; ++a) {
        expect(dim[a] / size[a]).toBeLessThanOrEqual(2);
        expect(size[a]).toBeLessThanOrEqual(dim[a]);
        for (let level = 1, n = size[a]; level < count && n > 1; ++level, n /= 2) expect(n % 2).toBe(0);
      }
    }
    expect([...getDirectVolumeLevelDim(Vec3.create(256, 256, 256), 4)]).toEqual([128, 128, 128]);
  });
});

describe('the program of the levels of a direct volume', () => {
  beforeEach(() => void vi.useFakeTimers());
  afterEach(() => void vi.useRealTimers());

  const CompletionStatus = 0x91b1;

  it('holds no frame while it links on WebGL, the one without drawn meanwhile', async () => {
    const gl = createGl(32, 32);
    const { getExtension, getProgramParameter } = gl;
    const linked: unknown[] = [];
    const done = new Set<unknown>();
    Object.assign(gl, {
      getExtension: (name: string) =>
        name === 'KHR_parallel_shader_compile'
          ? { COMPLETION_STATUS_KHR: CompletionStatus }
          : getExtension(name as any),
      getProgramParameter: (program: WebGLProgram, name: number) =>
        name === CompletionStatus ? done.has(program) : getProgramParameter(program, name),
      linkProgram: (program: WebGLProgram) => void linked.push(program),
    });
    const ctx = createContext(gl);
    const { resources } = ctx;
    const scene = Scene.create(ctx);
    scene.add(createDirectVolume());
    scene.commit();
    const [renderable] = scene.renderables;
    const dLevels = (renderable.values as any).dLevels as ValueCell<boolean>;
    const requests: PipelineRequest[] = [
      { item: renderable.renderItem, variant: 'color', state: RenderState.Default, target: {} as never },
    ];
    const isDrawable = () => resources.finalizePrograms(['color']);
    const select = (isWanted: boolean) => {
      const set = (value: boolean) => {
        if (dLevels.ref.value === value) return;
        ValueCell.update(dLevels, value);
        renderable.update();
      };
      selectCompiled(resources, isWanted, dLevels.ref.value, set, () => requests);
      return dLevels.ref.value;
    };
    const finish = async () => {
      for (const p of linked) done.add(p);
      await vi.advanceTimersByTimeAsync(200);
    };

    renderable.getProgram('color');
    resources.linkPrograms();
    await finish();
    expect(isDrawable()).toBe(true);

    const count = linked.length;
    for (let frame = 0; frame < 3; ++frame) {
      expect(select(true)).toBe(false);
      expect(isDrawable()).toBe(true);
    }
    // linking, once, and a frame asked for as it is done
    expect(linked.length).toBe(count + 1);
    expect(resources.pending.isReady()).toBe(false);
    const settled = vi.fn();
    resources.pending.settled.subscribe(settled);
    await finish();
    expect(settled).toHaveBeenCalled();
    expect(select(true)).toBe(true);
    expect(isDrawable()).toBe(true);
    expect(select(false)).toBe(false);
    expect(linked.length).toBe(count + 1);
    ctx.destroy();
  });
});
