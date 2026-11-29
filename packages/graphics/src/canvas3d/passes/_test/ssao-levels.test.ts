/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { getMultiScaleProps, SsaoParams } from '../ssao.js';

const Defaults = SsaoParams.multiScale.map('on').defaultValue;

describe('getMultiScaleProps', () => {
  it('keeps props within bounds', () => {
    expect(getMultiScaleProps({ baseRadius: 3, spacing: 2, reach: 1 })).toEqual({
      baseRadius: 3,
      spacing: 2,
      reach: 1,
    });
  });

  it('takes the defaults for a state from before the lattice', () => {
    const old = { levels: [{ radius: 2, bias: 1 }], nearThreshold: 10, farThreshold: 1500 } as any;
    expect(getMultiScaleProps(old)).toEqual(Defaults);
    expect(getMultiScaleProps(undefined)).toEqual(Defaults);
  });

  it('takes the default for each missing or not finite prop', () => {
    expect(getMultiScaleProps({ spacing: 2 })).toEqual({ ...Defaults, spacing: 2 });
    expect(getMultiScaleProps({ reach: Number.NaN, spacing: Number.POSITIVE_INFINITY })).toEqual(Defaults);
  });

  it('clamps to the params bounds', () => {
    const p = getMultiScaleProps({ baseRadius: 100, spacing: 0.5, reach: 10 });
    expect(p.baseRadius).toBe(20);
    expect(p.spacing).toBe(1);
    expect(p.reach).toBe(3);
  });
});
