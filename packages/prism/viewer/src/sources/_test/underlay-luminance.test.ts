/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { drawnUnderlayLuminance } from '../viewer-sources.js';

describe("an underlay's luminance for the theme", () => {
  const underlays = { shaderBackground: PD.Boolean(false) };

  it("is the underlay's where it draws, none while it waits or fails (the background's own colour then)", () => {
    const canvas = { underlays, underlayLuminance: 0.2 };
    expect(drawnUnderlayLuminance(canvas, {})).toBe(0.2);
    const pending = { shaderBackground: { state: 'pending' as const, message: 'Compiling the shader.' } };
    expect(drawnUnderlayLuminance(canvas, pending)).toBeUndefined();
    const error = { shaderBackground: { state: 'error' as const, message: 'The GLSL code does not compile.' } };
    expect(drawnUnderlayLuminance(canvas, error)).toBeUndefined();
    // another effect's status: the underlay's kept
    expect(drawnUnderlayLuminance(canvas, { dof: error.shaderBackground })).toBe(0.2);
    expect(drawnUnderlayLuminance({ underlays, underlayLuminance: undefined }, {})).toBeUndefined();
  });
});
