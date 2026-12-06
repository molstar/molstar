/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ShaderCode } from '@molstar/graphics/gl/shader-code';
import { FxaaParams, SmaaParams } from '../../passes/params.js';
import {
  type AntialiasingModeName,
  type AntialiasingProps,
  type AnyAntialiasingMode,
  createAntialiasingEffect,
} from '../antialiasing-effect.js';
import { AntialiasingEffect, FxaaMode, SmaaMode } from '../antialiasing.js';
import type { EffectContext, EffectIO } from '../effect.js';

/** a mode drawing nothing, recording the params it was updated with and the passes made */
function mode(name: AntialiasingModeName, log: { name: string; params: unknown }[], made: string[]) {
  const programs = [{ name: `${name}-program` } as unknown as ShaderCode];
  const defaults = PD.getDefaultValues(name === 'fxaa' ? FxaaParams : SmaaParams);
  return {
    name,
    programs,
    defaults,
    create: () => {
      made.push(name);
      return {
        update: (_: unknown, params: unknown) => log.push({ name, params }),
        render: () => {},
        setSize: () => {},
        getByteCount: () => 0,
        dispose: () => {},
      };
    },
  } as AnyAntialiasingMode;
}

const fxaa = { name: 'fxaa', params: { ...PD.getDefaultValues(FxaaParams), iterations: 3 } } as AntialiasingProps;
const smaa = { name: 'smaa', params: { ...PD.getDefaultValues(SmaaParams), edgeThreshold: 0.2 } } as AntialiasingProps;
const off = { name: 'off', params: {} } as AntialiasingProps;

describe('the antialiasing effect of the modes listed', () => {
  it('lists both modes by default', () => {
    expect(AntialiasingEffect.programs).toEqual([...FxaaMode.programs, ...SmaaMode.programs]);
    expect(AntialiasingEffect.programsFor?.(fxaa)).toBe(FxaaMode.programs);
    expect(AntialiasingEffect.programsFor?.(smaa)).toBe(SmaaMode.programs);
    expect(AntialiasingEffect.programsFor?.(off)).toEqual([]);
  });

  it('draws a mode not listed by the listed one with its defaults, nothing when off', () => {
    const log: { name: string; params: unknown }[] = [];
    const made: string[] = [];
    const only = mode('fxaa', log, made);
    const effect = createAntialiasingEffect([only]);
    expect(effect.id).toBe('antialiasing');
    expect(effect.programs).toEqual(only.programs);
    expect(effect.programsFor?.(smaa)).toBe(only.programs);
    expect(effect.isEnabled(smaa, undefined as never)).toBe(true);
    expect(effect.isEnabled(off, undefined as never)).toBe(false);
    expect(createAntialiasingEffect([]).isEnabled(smaa, undefined as never)).toBe(false);

    const instance = effect.create({ width: 4, height: 4 } as EffectContext);
    const io = { input: {}, output: {}, viewport: {} } as unknown as EffectIO;
    instance.plan(undefined as never, io, off);
    expect(made).toEqual([]);
    instance.plan(undefined as never, io, smaa);
    instance.plan(undefined as never, io, fxaa);
    expect(log).toEqual([
      { name: 'fxaa', params: PD.getDefaultValues(FxaaParams) },
      { name: 'fxaa', params: fxaa.params },
    ]);
    expect(made).toEqual(['fxaa']);
  });

  it('makes each listed mode when first drawn', () => {
    const log: { name: string; params: unknown }[] = [];
    const made: string[] = [];
    const effect = createAntialiasingEffect([mode('fxaa', log, made), mode('smaa', log, made)]);
    const instance = effect.create({ width: 4, height: 4 } as EffectContext);
    const io = { input: {}, output: {}, viewport: {} } as unknown as EffectIO;
    instance.plan(undefined as never, io, smaa);
    expect(made).toEqual(['smaa']);
    expect(log).toEqual([{ name: 'smaa', params: smaa.params }]);
    instance.plan(undefined as never, io, fxaa);
    expect(made).toEqual(['smaa', 'fxaa']);
  });
});
