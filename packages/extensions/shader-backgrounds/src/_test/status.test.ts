/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { EffectContext } from '@molstar/graphics/canvas3d/effects/effect';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  createShaderBackgroundEffect,
  ShaderBackgroundEffect,
  type ShaderBackgroundProps,
  type ShaderBackgroundValues,
  statusOf,
} from '../effect.js';
import { SkyPreset } from '../presets.js';

const Defaults = PD.getDefaultValues(
  (ShaderBackgroundEffect.param as PD.Mapped<any>).map('on').params as PD.Params,
) as ShaderBackgroundValues;
const on = (p: Partial<ShaderBackgroundValues>): ShaderBackgroundProps => ({
  name: 'on',
  params: { ...Defaults, ...p },
});
const off: ShaderBackgroundProps = { name: 'off', params: {} };

describe('the shader background for the settings', () => {
  it('says what it waits for or why it fails, nothing where it draws or is off', () => {
    expect(statusOf({ state: 'off' })).toBeUndefined();
    expect(statusOf({ state: 'ready', language: 'wgsl', reads: { time: false, pointer: false } })).toBeUndefined();
    expect(statusOf({ state: 'compiling' })).toEqual({ state: 'pending', message: 'Compiling the shader.' });
    const errors = [{ message: "unresolved value 'missing'", line: 2, column: 5 }];
    expect(statusOf({ state: 'error', language: 'glsl', errors })).toEqual({
      state: 'error',
      message: 'The GLSL code does not compile.',
      errors,
    });
    // a preset not listed (a session's, of an app not here): its message
    expect(statusOf({ state: 'error', errors: [{ message: "no preset 'gone'" }] })).toEqual({
      state: 'error',
      message: "no preset 'gone'.",
    });
  });

  it('tells nothing while off, whatever it last was on a context', () => {
    // a context it never drew on: off
    const graphics = {} as GraphicsContext;
    expect(ShaderBackgroundEffect.status!(graphics, on({}))).toBeUndefined();
    expect(ShaderBackgroundEffect.status!(graphics, off)).toBeUndefined();
  });

  it('keeps the states of the other instances on a context when one is disposed', () => {
    const graphics = { capabilities: { backend: 'webgl' } } as unknown as GraphicsContext;
    const ctx = { graphics, targets: {}, width: 1, height: 1, input: {} } as unknown as EffectContext;
    const gone = on({ preset: { name: 'gone', params: {} } });
    const missing = on({ preset: { name: 'missing', params: {} } });
    const a = ShaderBackgroundEffect.create(ctx);
    const b = ShaderBackgroundEffect.create(ctx);
    // a preset not listed: an error, without a program
    expect(a.isSupported!(gone)).toBe(false);
    expect(b.isSupported!(missing)).toBe(false);
    expect(ShaderBackgroundEffect.status!(graphics, gone)?.state).toBe('error');
    b.dispose();
    expect(ShaderBackgroundEffect.status!(graphics, gone)?.state).toBe('error');
    expect(ShaderBackgroundEffect.status!(graphics, missing)).toBeUndefined();
    a.dispose();
    expect(ShaderBackgroundEffect.status!(graphics, gone)).toBeUndefined();
  });

  it("says a preset without its backend's code cannot be drawn, without a program (a build of the other backend)", () => {
    const graphics = { capabilities: { backend: 'webgl' } } as unknown as GraphicsContext;
    const ctx = { graphics, targets: {}, width: 1, height: 1, input: {} } as unknown as EffectContext;
    const effect = createShaderBackgroundEffect([{ ...SkyPreset, id: 'wgsl-only', glsl: undefined }]);
    const props: ShaderBackgroundProps = {
      name: 'on',
      params: { ...Defaults, preset: { name: 'wgsl-only', params: {} } },
    };
    const instance = effect.create(ctx);
    expect(instance.isSupported!(props)).toBe(false);
    expect(effect.status!(graphics, props)).toEqual({
      state: 'error',
      message: "the preset 'wgsl-only' has no GLSL code.",
    });
    // what it reads: the code it has
    expect(effect.readsPointer!(props)).toBe(false);
    instance.dispose();
  });

  it("tells a preset's luminance, of its colours' values, none for a preset not listed or while off", () => {
    // the measured one at the defaults
    expect(ShaderBackgroundEffect.luminance!(on({}))).toBeCloseTo(0.35, 6);
    const dark = Color.fromNormalizedRgb(0.05, 0.05, 0.08);
    const darker = ShaderBackgroundEffect.luminance!(
      on({ preset: { name: 'sky', params: { zenith: dark, horizon: dark, ground: dark } } }),
    );
    expect(darker).toBeLessThan(0.05);
    // a colour not given: its default's
    expect(ShaderBackgroundEffect.luminance!(on({ preset: { name: 'sky', params: {} } }))).toBeCloseTo(0.35, 6);
    // a preset of a number: that number
    expect(ShaderBackgroundEffect.luminance!(on({ preset: { name: 'stars', params: {} } }))).toBe(0.003);
    expect(ShaderBackgroundEffect.luminance!(on({ preset: { name: 'gone', params: {} } }))).toBeUndefined();
    expect(ShaderBackgroundEffect.luminance!(off)).toBeUndefined();
    expect(typeof SkyPreset.luminance).toBe('function');
  });

  it("defaults to the first preset with its params' defaults, each preset's params under its name", () => {
    expect(Defaults.preset).toEqual({ name: 'sky', params: PD.getDefaultValues(SkyPreset.params!) });
    const param = (ShaderBackgroundEffect.param as PD.Mapped<any>).map('on') as PD.Group<any>;
    const preset = param.params.preset as PD.Mapped<any>;
    const ids = preset.select.options.map((o: [string, string]) => o[0]);
    expect(ids).toEqual(['sky', 'stars', 'clouds', 'spotlight', 'waves', 'cell', 'tissue', 'blood']);
    // the colour space a preset returns is the preset's (`ShaderBackgroundPreset.output`), not a setting
    expect(Object.keys(param.params)).not.toContain('output');
    const stars = Object.keys((preset.map('stars') as PD.Group<any>).params);
    expect(stars).toEqual(['scale', 'density', 'brightness', 'twinkle', 'color']);
  });
});
