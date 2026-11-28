/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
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
    expect(statusOf({ state: 'loading' })).toEqual({ state: 'pending', message: 'Loading the code.' });
    expect(statusOf({ state: 'unsupported', language: 'wgsl' })).toEqual({
      state: 'error',
      message: 'No WGSL code: this canvas draws with WebGPU.',
    });
    const errors = [{ message: "unresolved value 'missing'", line: 2, column: 5 }];
    expect(statusOf({ state: 'error', language: 'glsl', errors })).toEqual({
      state: 'error',
      message: 'The GLSL code does not compile.',
      errors,
    });
    // a source's error (a load, the cap): its message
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

  it("tells a preset's luminance, none for custom code or while off", () => {
    expect(ShaderBackgroundEffect.luminance!(on({}))).toBe(SkyPreset.luminance);
    expect(ShaderBackgroundEffect.luminance!(on({ source: { name: 'custom', params: { glsl: 'x', wgsl: '' } } }))).toBe(
      undefined,
    );
    expect(ShaderBackgroundEffect.luminance!(off)).toBeUndefined();
  });
});
