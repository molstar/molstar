/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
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
    expect(ids).toEqual(['sky', 'stars', 'clouds', 'aurora', 'spotlight', 'waves', 'cell', 'tissue', 'blood']);
    // the colour space a preset returns is the preset's (`ShaderBackgroundPreset.output`), not a setting
    expect(Object.keys(param.params)).not.toContain('output');
    const stars = Object.keys((preset.map('stars') as PD.Group<any>).params);
    expect(stars).toEqual(['scale', 'density', 'brightness', 'twinkle', 'color']);
  });
});
