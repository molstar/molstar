/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { RenderPassTarget, RenderTargetType } from '@molstar/graphics/gl/context';
import type { RenderTarget } from '@molstar/graphics/gl/render-target';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { ICamera } from '../../camera.js';
import type { PassBuilder } from '../../passes/pass-builder.js';
import type { PassTargets } from '../../passes/pass-targets.js';
import { FrameProductTable } from '../../passes/products.js';
import { EffectChain } from '../chain.js';
import { type EffectStage, ImageStages, type ScreenEffect } from '../effect.js';
import { EffectList } from '../effect-list.js';
import { ToneMappingEffect } from '../tone-mapping.js';

let nextTarget = 0;
/** the ids of the targets destroyed */
const destroyed: number[] = [];
/** a target of `type` (`createRenderTarget`'s fourth argument) */
function fakeTarget(_w = 8, _h = 8, _depth = 'none', type: RenderTargetType = 'uint8'): RenderTarget {
  const id = nextTarget++;
  const texture = { id } as unknown as Texture;
  return {
    id,
    texture,
    getWidth: () => 8,
    getHeight: () => 8,
    setSize: () => {},
    getByteCount: () => 0,
    getType: () => type,
    setType: (t: RenderTargetType) => {
      type = t;
    },
    destroy: () => destroyed.push(id),
  } as any;
}

/** a context with half-float targets it filters (the HDR colour type `fp16`) */
const targets = {
  graphics: { capabilities: { halfFloatRenderTarget: true, halfFloatTextureLinear: true } },
  createRenderTarget: fakeTarget,
} as unknown as PassTargets;
const builder = {
  drawing: true,
  begin: () => {},
  quad: () => {},
  clear: () => {},
  setType: (t: RenderTarget, type: RenderTargetType) => t.setType(type),
  typeOf: (t: RenderTarget) => t.getType(),
} as unknown as PassBuilder;
const camera = { viewport: { x: 0, y: 0, width: 8, height: 8 } } as ICamera;
const scene = {} as Scene;

/** what the effects drew: their id, input texture and output */
type Draw = { id: string; input: Texture; output: RenderPassTarget };

function effect(
  id: string,
  stage: EffectStage,
  draws: Draw[],
  options: {
    order?: number;
    supported?: boolean;
    phase?: 'sample' | 'output';
    belowHelpers?: boolean;
    underlay?: boolean;
  } = {},
): ScreenEffect<boolean> {
  return {
    id,
    param: PD.Boolean(false),
    stage,
    order: options.order ?? 0,
    phase: options.phase,
    belowHelpers: options.belowHelpers,
    underlay: options.underlay,
    reads: [],
    programs: [],
    isEnabled: (on) => on,
    create: () => ({
      isSupported: () => options.supported ?? true,
      plan: (_b, io) => draws.push({ id, input: io.input, output: io.output }),
      setSize: () => {},
      getByteCount: () => 0,
      dispose: () => {},
    }),
  };
}

describe('EffectChain', () => {
  it('skips an effect whose instance cannot be made, said once, the others drawn', () => {
    const draws: Draw[] = [];
    const broken: ScreenEffect<boolean> = {
      ...effect('broken', 'optics', draws),
      create: () => {
        throw new Error('no program');
      },
    };
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const chain = new EffectChain(targets, [broken, effect('aa', 'antialias', draws)], 8, 8);
    const io = { input: fakeTarget(), products: new FrameProductTable(), camera, scene };
    const props = { enabled: true, broken: true, aa: true };
    expect(() => chain.plan(builder, io, props)).not.toThrow();
    chain.plan(builder, io, props);
    expect(draws.map((d) => d.id)).toEqual(['aa', 'aa']);
    expect(chain.isEnabled({ enabled: true, broken: true }, scene)).toBe(false);
    expect(error).toHaveBeenCalledTimes(1);
    chain.dispose();
  });

  it('drops the instance of a descriptor no list holds any more, one another list holds kept', () => {
    const draws: Draw[] = [];
    const disposed: string[] = [];
    const withDispose = (e: ScreenEffect<boolean>, tag: string): ScreenEffect<boolean> => ({
      ...e,
      create: (ctx) => ({ ...e.create(ctx), dispose: () => disposed.push(tag) }),
    });
    const first = withDispose(effect('fx', 'optics', draws), 'first');
    const list = new EffectList([first]);
    const other = new EffectList([first]);
    const chain = new EffectChain(targets, list.screen, 8, 8);
    const io = { input: fakeTarget(), products: new FrameProductTable(), camera, scene };
    chain.plan(builder, io, { enabled: true, fx: true });
    // replaced in one list: still in the other, its instance kept
    const second = withDispose(effect('fx', 'optics', draws), 'second');
    list.replace(second);
    expect(disposed).toEqual([]);
    // in none: dropped, the new one made on its use
    other.remove(first);
    expect(disposed).toEqual(['first']);
    chain.use(list.screen);
    chain.plan(builder, io, { enabled: true, fx: true });
    list.remove(second);
    expect(disposed).toEqual(['first', 'second']);
    chain.dispose();
    expect(disposed).toEqual(['first', 'second']);
  });

  it('destroys its own targets when disposed', () => {
    const first = nextTarget;
    const chain = new EffectChain(targets, [], 8, 8);
    const made = nextTarget - first;
    chain.dispose();
    expect(made).toBe(5);
    expect(destroyed.filter((id) => id >= first).sort((a, b) => a - b)).toEqual([0, 1, 2, 3, 4].map((i) => first + i));
  });

  it('runs the enabled effects in stage order, each over the last one, the last into the output', () => {
    const draws: Draw[] = [];
    const effects = [
      effect('final', 'final', draws),
      effect('b', 'optics', draws, { order: 1 }),
      effect('aa', 'antialias', draws),
      effect('a', 'optics', draws, { order: 1 }),
      effect('first', 'optics', draws, { order: 0 }),
    ];
    // in stage order as listed (`EffectList.screen`)
    const chain = new EffectChain(targets, new EffectList(effects).screen, 8, 8);
    const input = fakeTarget();
    const io = { input, products: new FrameProductTable(), camera, scene };
    const props = { enabled: true, final: true, b: true, aa: true, a: true, first: true };

    expect(chain.plan(builder, { ...io, output: 'drawing-buffer' }, props)).toBe('output');
    expect(draws.map((d) => d.id)).toEqual(['first', 'a', 'b', 'aa', 'final']);
    expect(draws[0].input).toBe(input.texture);
    for (let i = 1; i < draws.length; ++i) {
      // each reads what the one before drew, never the target it draws into
      expect(draws[i].input).toBe((draws[i - 1].output as RenderTarget).texture);
      expect(draws[i].output).not.toBe(draws[i - 1].output);
    }
    expect(draws[4].output).toBe('drawing-buffer');

    // without an output, the chain's target
    draws.length = 0;
    chain.plan(builder, io, { enabled: true, aa: true });
    expect(draws).toEqual([{ id: 'aa', input: input.texture, output: chain.target }]);
  });

  it('makes no instance of an effect of another stage or phase than planned, the overlay not drawn', () => {
    const draws: Draw[] = [];
    const dof = effect('dof', 'optics', draws);
    const create = vi.spyOn(dof, 'create');
    const chain = new EffectChain(targets, [dof, effect('aa', 'antialias', draws)], 8, 8);
    const io = { input: fakeTarget(), products: new FrameProductTable(), camera, scene };
    // the antialias stage alone (as the marking pass's chain plans it): DOF on, never made
    chain.plan(builder, io, { enabled: true, dof: true, aa: true }, ['antialias']);
    expect(chain.isEnabled({ enabled: true, dof: true, aa: true }, scene, ['antialias'])).toBe(true);
    expect(draws.map((d) => d.id)).toEqual(['aa']);
    expect(create).not.toHaveBeenCalled();
    // where the overlay is drawn, every effect that draws counts (where it goes): made
    chain.isEnabled({ enabled: true, dof: true, aa: true }, scene, ['antialias'], undefined, true);
    expect(create).toHaveBeenCalledTimes(1);
  });

  it('skips the effects disabled, unsupported or of other stages, and draws none where post-processing is off', () => {
    const draws: Draw[] = [];
    const effects = [
      effect('aa', 'antialias', draws),
      effect('missing', 'optics', draws, { supported: false }),
      effect('sharpen', 'final', draws),
    ];
    const chain = new EffectChain(targets, effects, 8, 8);
    const io = { input: fakeTarget(), products: new FrameProductTable(), camera, scene };

    expect(chain.isEnabled({ enabled: true, missing: true }, scene)).toBe(false);
    expect(chain.plan(builder, io, { enabled: true, missing: true })).toBeUndefined();
    expect(chain.isEnabled({ enabled: false, aa: true }, scene)).toBe(false);
    expect(chain.isEnabled({ enabled: true, sharpen: true }, scene, ['antialias'])).toBe(false);

    chain.plan(builder, io, { enabled: true, aa: true, sharpen: true, missing: true }, ['antialias']);
    expect(draws.map((d) => d.id)).toEqual(['aa']);
    expect(draws).toHaveLength(1);
  });

  it('draws the overlay after the image stage, into a target of the chain where the output is the drawing buffer', () => {
    const draws: Draw[] = [];
    const chain = new EffectChain(targets, [effect('dof', 'optics', draws), effect('aa', 'antialias', draws)], 8, 8);
    const io = { input: fakeTarget(), products: new FrameProductTable(), camera, scene };
    const overlays: RenderTarget[] = [];
    const overlay = (_b: PassBuilder, target: RenderTarget) => {
      overlays.push(target);
      draws.push({ id: 'overlay', input: target.texture, output: target });
    };

    // followed by antialiasing: over the image stage's result, which antialiasing then reads
    let result = chain.plan(
      builder,
      { ...io, output: 'drawing-buffer' },
      { enabled: true, dof: true, aa: true },
      undefined,
      overlay,
    );
    expect(result).toBe('output');
    expect(draws.map((d) => d.id)).toEqual(['dof', 'overlay', 'aa']);
    expect(draws[2].input).toBe(overlays[0].texture);

    // last, to the drawing buffer: into a chain target, returned for the caller to copy
    draws.length = 0;
    overlays.length = 0;
    result = chain.plan(builder, { ...io, output: 'drawing-buffer' }, { enabled: true, dof: true }, undefined, overlay);
    expect(result).toBe(overlays[0]);
    expect(draws[0].output).toBe(overlays[0]);

    // last, to a target: over the output
    draws.length = 0;
    overlays.length = 0;
    const output = fakeTarget();
    result = chain.plan(builder, { ...io, output }, { enabled: true, dof: true }, undefined, overlay);
    expect(result).toBe('output');
    expect(overlays).toEqual([output]);

    // no image effect drew: none (the caller draws it before the chain)
    draws.length = 0;
    overlays.length = 0;
    chain.plan(builder, { ...io, output }, { enabled: true, aa: true }, undefined, overlay);
    expect(overlays).toEqual([]);
  });

  it("draws the overlay after the last of the image's groups (optics, color, look), before antialiasing", () => {
    const draws: Draw[] = [];
    const chain = new EffectChain(
      targets,
      [
        effect('dof', 'optics', draws),
        effect('grade', 'color', draws),
        effect('fringe', 'look', draws, { phase: 'output' }),
        effect('aa', 'antialias', draws),
        effect('cas', 'final', draws),
      ],
      8,
      8,
    );
    const io = { input: fakeTarget(), products: new FrameProductTable(), camera, scene };
    const overlay = (_b: PassBuilder, target: RenderTarget) =>
      draws.push({ id: 'overlay', input: target.texture, output: target });
    const all = { enabled: true, dof: true, grade: true, fringe: true, aa: true, cas: true };
    chain.plan(builder, { ...io, overlay: true }, all, undefined, overlay);
    expect(draws.map((d) => d.id)).toEqual(['dof', 'grade', 'fringe', 'overlay', 'aa', 'cas']);
    // the color group alone of the image's: the overlay after it
    draws.length = 0;
    chain.plan(builder, io, { enabled: true, grade: true, aa: true }, undefined, overlay);
    expect(draws.map((d) => d.id)).toEqual(['grade', 'overlay', 'aa']);
    // where the overlay is drawn, the image's effects run per sample whatever their phase (the look group's included)
    expect(chain.isEnabled({ enabled: true, fringe: true }, scene, ImageStages, 'sample', true)).toBe(true);
    expect(chain.isEnabled({ enabled: true, fringe: true }, scene, ImageStages, 'sample', false)).toBe(false);
  });

  it('draws the overlay over an effect of a later stage under the helpers (`belowHelpers`), those up to it per sample', () => {
    const draws: Draw[] = [];
    const chain = new EffectChain(
      targets,
      [
        effect('grade', 'color', draws),
        effect('aa', 'antialias', draws),
        effect('cas', 'final', draws, { order: 0, phase: 'output' }),
        effect('pixelate', 'final', draws, { order: 1, phase: 'output', belowHelpers: true }),
        effect('dither', 'final', draws, { order: 2, phase: 'output' }),
      ],
      8,
      8,
    );
    const io = { input: fakeTarget(), products: new FrameProductTable(), camera, scene };
    const overlay = (_b: PassBuilder, target: RenderTarget) =>
      draws.push({ id: 'overlay', input: target.texture, output: target });
    const all = { enabled: true, grade: true, aa: true, cas: true, pixelate: true, dither: true };
    chain.plan(builder, { ...io, overlay: true }, all, undefined, overlay);
    expect(draws.map((d) => d.id)).toEqual(['grade', 'aa', 'cas', 'pixelate', 'overlay', 'dither']);
    expect(chain.drawsHelpers(all, scene, 'sample', true)).toBe(true);
    // with the overlay: up to the pixelation per sample whatever their phase, the dither after it on the average
    draws.length = 0;
    chain.plan(builder, { ...io, phase: 'sample', overlay: true }, all, undefined, overlay);
    expect(draws.map((d) => d.id)).toEqual(['grade', 'aa', 'cas', 'pixelate', 'overlay']);
    draws.length = 0;
    chain.plan(builder, { ...io, phase: 'output', overlay: true }, all, undefined, overlay);
    expect(draws.map((d) => d.id)).toEqual(['dither']);
    expect(chain.drawsHelpers(all, scene, 'output', true)).toBe(false);
    // the pixelation alone: still under the helpers
    expect(chain.drawsHelpers({ enabled: true, pixelate: true }, scene, 'sample', true)).toBe(true);
    // without the overlay (no callback, as the draw pass passes none): each in its own phase
    draws.length = 0;
    chain.plan(builder, { ...io, phase: 'output' }, all);
    expect(draws.map((d) => d.id)).toEqual(['cas', 'pixelate', 'dither']);
    expect(chain.drawsHelpers({ enabled: true, aa: true, dither: true }, scene, undefined, true)).toBe(false);
  });

  it('has an underlay where one draws, in any phase; not where off, unsupported or post-processing is off', () => {
    const sky = effect('sky', 'optics', [], { underlay: true, phase: 'output' });
    const broken = effect('broken', 'optics', [], { underlay: true, supported: false });
    const dof = effect('dof', 'optics', []);
    const chain = new EffectChain(targets, new EffectList([sky, broken, dof]).screen, 8, 8);
    expect(chain.hasUnderlay({ enabled: true, sky: true }, scene)).toBe(true);
    expect(chain.hasUnderlay({ enabled: true, sky: false, dof: true }, scene)).toBe(false);
    expect(chain.hasUnderlay({ enabled: true, broken: true }, scene)).toBe(false);
    expect(chain.hasUnderlay({ enabled: false, sky: true }, scene)).toBe(false);
  });

  it("draws a view's effects (`use`), one instance per effect across views", () => {
    const draws: Draw[] = [];
    let made = 0;
    const counted = (e: ScreenEffect<boolean>): ScreenEffect<boolean> => ({
      ...e,
      create: (c) => (made++, e.create(c)),
    });
    const dof = counted(effect('dof', 'optics', draws));
    const aa = counted(effect('aa', 'antialias', draws));
    const chain = new EffectChain(targets, [dof, aa], 8, 8);
    const io = { input: fakeTarget(), products: new FrameProductTable(), camera, scene };
    const props = { enabled: true, dof: true, aa: true };

    chain.plan(builder, io, props);
    expect(draws.map((d) => d.id)).toEqual(['dof', 'aa']);

    // a view listing antialiasing only: depth of field not drawn though its value is on
    draws.length = 0;
    chain.use([aa]);
    expect(chain.isEnabled(props, scene, ImageStages)).toBe(false);
    chain.plan(builder, io, props);
    expect(draws.map((d) => d.id)).toEqual(['aa']);

    chain.use([dof, aa]);
    chain.plan(builder, io, props);
    expect(made).toBe(2);
  });

  it('draws the output step where the input keeps light above 1, the effects before it into half-float targets', () => {
    const draws: Draw[] = [];
    const values: unknown[] = [];
    // the output step's instance faked (no programs here)
    const create = vi.spyOn(ToneMappingEffect, 'create').mockImplementation(() => ({
      plan: (_b, io, value) => {
        values.push(value);
        draws.push({ id: 'toneMapping', input: io.input, output: io.output });
      },
      setSize: () => {},
      getByteCount: () => 0,
      dispose: () => {},
    }));
    try {
      const list = new EffectList([
        effect('dof', 'optics', draws),
        ToneMappingEffect,
        effect('aa', 'antialias', draws),
      ]);
      expect(list.screen.map((e) => e.id)).toEqual(['dof', 'toneMapping', 'aa']);
      const chain = new EffectChain(targets, list.screen, 8, 8);
      const io = { input: fakeTarget(8, 8, 'none', 'fp16'), products: new FrameProductTable(), camera, scene };
      const off = { name: 'off', params: {} };
      const props = { enabled: true, dof: true, aa: true, toneMapping: off };

      // an 8-bit input: tone mapping off draws nothing
      expect(chain.isEnabled({ enabled: true, toneMapping: off }, scene)).toBe(false);
      chain.plan(builder, io, props);
      expect(draws.map((d) => d.id)).toEqual(['dof', 'aa']);

      // light above 1 kept: the output step draws, off as a clamp; DOF before it into a half-float target, the step
      // into an 8-bit one, antialiasing after it reads that
      draws.length = 0;
      chain.setHdr(true);
      expect(chain.isEnabled({ enabled: true, toneMapping: off }, scene)).toBe(true);
      chain.plan(builder, { ...io, output: 'drawing-buffer' }, props);
      expect(draws.map((d) => d.id)).toEqual(['dof', 'toneMapping', 'aa']);
      expect((draws[0].output as RenderTarget).getType()).toBe('fp16');
      expect((draws[1].output as RenderTarget).getType()).toBe('uint8');
      expect(draws[2].input).toBe((draws[1].output as RenderTarget).texture);
      expect(values).toEqual([off]);
      // not listed in the props (a canvas without it in its params): off
      draws.length = 0;
      values.length = 0;
      chain.plan(builder, io, { enabled: true });
      expect(values).toEqual([off]);
      // not where the effects run once on an accumulated image (the samples were mapped)
      expect(chain.isEnabled({ enabled: true, toneMapping: off }, scene, undefined, 'output')).toBe(false);
    } finally {
      create.mockRestore();
    }
  });

  it('in linear light runs the output step once on the accumulated image, the samples kept in linear light', () => {
    const draws: Draw[] = [];
    const linear: boolean[] = [];
    const create = vi.spyOn(ToneMappingEffect, 'create').mockImplementation(() => ({
      plan: (_b, io) => {
        linear.push(!!io.linear);
        draws.push({ id: 'toneMapping', input: io.input, output: io.output });
      },
      setSize: () => {},
      getByteCount: () => 0,
      dispose: () => {},
    }));
    try {
      const aa = effect('aa', 'antialias', draws);
      const list = new EffectList([ToneMappingEffect, aa]);
      const chain = new EffectChain(targets, list.screen, 8, 8);
      chain.setHdr(true);
      chain.setColorSpace('linear');
      const io = { input: fakeTarget(8, 8, 'none', 'fp16'), products: new FrameProductTable(), camera, scene };
      const props = { enabled: true, aa: true, toneMapping: { name: 'off', params: {} } };

      // a sample: antialiasing alone, into half-float (the light kept), the chain's target half-float (accumulated)
      chain.plan(builder, { ...io, phase: 'sample' }, props);
      expect(draws.map((d) => d.id)).toEqual(['aa']);
      expect(draws[0].output).toBe(chain.target);
      expect(chain.target.getType()).toBe('fp16');

      // the accumulated image: the output step, once, on linear light
      draws.length = 0;
      expect(chain.isEnabled(props, scene, undefined, 'output')).toBe(true);
      chain.plan(builder, { ...io, phase: 'output', output: 'drawing-buffer' }, props);
      expect(draws.map((d) => d.id)).toEqual(['toneMapping']);
      expect(linear).toEqual([true]);

      // display: the output step per sample again, the chain's target 8-bit
      draws.length = 0;
      chain.setColorSpace('display');
      chain.plan(builder, { ...io, phase: 'sample' }, props);
      expect(draws.map((d) => d.id)).toEqual(['toneMapping', 'aa']);
      expect(chain.target.getType()).toBe('uint8');
      expect(chain.isEnabled(props, scene, undefined, 'output')).toBe(false);
    } finally {
      create.mockRestore();
    }
  });

  it('draws the output step where the input keeps light above 1, also with the effects off or a view without it', () => {
    const draws: Draw[] = [];
    const values: unknown[] = [];
    const create = vi.spyOn(ToneMappingEffect, 'create').mockImplementation(() => ({
      plan: (_b, io, value) => {
        values.push(value);
        draws.push({ id: 'toneMapping', input: io.input, output: io.output });
      },
      setSize: () => {},
      getByteCount: () => 0,
      dispose: () => {},
    }));
    try {
      const off = { name: 'off', params: {} };
      const on = { name: 'on', params: {} };
      // a view listing no output step (an application's own effects): it draws at its stage, after the optics
      const list = new EffectList([effect('dof', 'optics', draws), effect('aa', 'antialias', draws)]);
      const chain = new EffectChain(targets, list.screen, 8, 8);
      chain.setHdr(true);
      chain.setColorSpace('linear');
      const io = { input: fakeTarget(8, 8, 'none', 'fp16'), products: new FrameProductTable(), camera, scene };
      chain.plan(builder, io, { enabled: true, dof: true, aa: true, toneMapping: on });
      expect(draws.map((d) => d.id)).toEqual(['dof', 'toneMapping', 'aa']);
      expect(values).toEqual([on]);

      // the effects off (post-processing disabled): the output step alone, as a clamp whatever its value
      draws.length = 0;
      values.length = 0;
      expect(chain.isEnabled({ enabled: false, toneMapping: on }, scene)).toBe(true);
      chain.plan(builder, io, { enabled: false, dof: true, aa: true, toneMapping: on });
      expect(draws.map((d) => d.id)).toEqual(['toneMapping']);
      expect(values).toEqual([off]);

      // no light above 1 kept: nothing draws with the effects off
      chain.setHdr(false);
      expect(chain.isEnabled({ enabled: false, toneMapping: on }, scene)).toBe(false);
    } finally {
      create.mockRestore();
    }
  });

  it('draws an underlay first whatever its stage: beneath the output step, of the first stage for its filters', () => {
    const draws: Draw[] = [];
    const create = vi.spyOn(ToneMappingEffect, 'create').mockImplementation(() => ({
      plan: (_b, io) => draws.push({ id: 'toneMapping', input: io.input, output: io.output }),
      setSize: () => {},
      getByteCount: () => 0,
      dispose: () => {},
    }));
    try {
      const sky = effect('sky', 'final', draws, { underlay: true });
      const list = new EffectList([sky, effect('dof', 'optics', draws), effect('aa', 'antialias', draws)]);
      const chain = new EffectChain(targets, list.screen, 8, 8);
      chain.setHdr(true);
      chain.setColorSpace('linear');
      const io = { input: fakeTarget(8, 8, 'none', 'fp16'), products: new FrameProductTable(), camera, scene };
      const props = { enabled: true, sky: true, dof: true, aa: true, toneMapping: { name: 'on', params: {} } };
      chain.plan(builder, io, props);
      expect(draws.map((d) => d.id)).toEqual(['sky', 'dof', 'toneMapping', 'aa']);
      // in the chains of the first stage (`optics`), not in those of its declared one
      expect(chain.isEnabled({ enabled: true, sky: true }, scene, ['final'])).toBe(false);
      expect(chain.isEnabled({ enabled: true, sky: true }, scene, ['optics'])).toBe(true);
    } finally {
      create.mockRestore();
    }
  });

  it("places the output step by the class constraints of its stage's effects, and clamps where its id is another's", () => {
    const draws: Draw[] = [];
    const values: unknown[] = [];
    const create = vi.spyOn(ToneMappingEffect, 'create').mockImplementation(() => ({
      plan: (_b, io, value) => {
        values.push(value);
        draws.push({ id: 'toneMapping', input: io.input, output: io.output });
      },
      setSize: () => {},
      getByteCount: () => 0,
      dispose: () => {},
    }));
    try {
      const on = { name: 'on', params: {} };
      // of the colour stage, ordered after the output step but declared before it
      const early: ScreenEffect<boolean> = { ...effect('early', 'color', draws, { order: 0 }), before: ['tone'] };
      const chain = new EffectChain(targets, new EffectList([early]).screen, 8, 8);
      chain.setHdr(true);
      const io = { input: fakeTarget(8, 8, 'none', 'fp16'), products: new FrameProductTable(), camera, scene };
      chain.plan(builder, io, { enabled: true, early: true, toneMapping: on });
      expect(draws.map((d) => d.id)).toEqual(['early', 'toneMapping']);

      // a descriptor of its own id in its place (a replacement): drawn with that value, the output step a clamp
      draws.length = 0;
      values.length = 0;
      const custom = effect('toneMapping', 'color', draws, { order: -20 });
      chain.use(new EffectList([custom]).screen);
      chain.plan(builder, io, { enabled: true, toneMapping: true });
      expect(draws.map((d) => d.id)).toEqual(['toneMapping', 'toneMapping']);
      expect(values).toEqual([{ name: 'off', params: {} }]);
      chain.dispose();
    } finally {
      create.mockRestore();
    }
  });
});
