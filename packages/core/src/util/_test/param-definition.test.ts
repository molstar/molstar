/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { ParamDefinition as PD } from '../param-definition.js';

describe('PD.isParamEqual', () => {
  it('compares array and typed-array values by index, not by keys (perf-audit-2 01/P8)', () => {
    const p = PD.Value<any>(undefined);
    const keys = vi.spyOn(Object, 'keys');
    expect(PD.isParamEqual(p, [1, 2, 3], [1, 2, 3])).toBe(true);
    expect(PD.isParamEqual(p, [1, 2, 3], [1, 2, 4])).toBe(false);
    expect(PD.isParamEqual(p, [1, 2], [1, 2, 3])).toBe(false);
    expect(PD.isParamEqual(p, Float32Array.of(1, 2), Float32Array.of(1, 2))).toBe(true);
    expect(PD.isParamEqual(p, Float32Array.of(1, 2), Float32Array.of(1, 3))).toBe(false);
    expect(keys).not.toHaveBeenCalled();
    keys.mockRestore();
    // objects as before
    expect(PD.isParamEqual(p, { a: 1 }, { a: 1 })).toBe(true);
    expect(PD.isParamEqual(p, { a: 1 }, { a: 2 })).toBe(false);
  });
});

describe('PD.ObjectList', () => {
  it('uses the item constructor given, else the element defaults', () => {
    const element = { name: PD.Text('c'), level: PD.Numeric(1) };
    expect(PD.ObjectList(element, (e) => e.name).ctor()).toEqual({ name: 'c', level: 1 });
    const p = PD.ObjectList(element, (e) => e.name, { ctor: () => ({ name: 'new', level: 5 }) });
    expect(p.ctor()).toEqual({ name: 'new', level: 5 });
  });
});

describe('PD.Group switchedBy', () => {
  it('names the boolean that switches the group, the value keeping its shape', () => {
    const g = PD.Group({ enabled: PD.Boolean(false), steps: PD.Numeric(3) }, { switchedBy: 'enabled' });
    expect(g.switchedBy).toBe('enabled');
    expect(g.defaultValue).toEqual({ enabled: false, steps: 3 });
    expect(PD.Group({ enabled: PD.Boolean(false) }).switchedBy).toBeUndefined();
  });

  it('throws where the group is made when the key names no boolean among its params', () => {
    expect(() => PD.Group({ steps: PD.Numeric(3) }, { switchedBy: 'steps' })).toThrow(/switchedBy 'steps'/);
    expect(() => PD.Group({ steps: PD.Numeric(3) }, { switchedBy: 'on' as never })).toThrow(/switchedBy 'on'/);
  });
});
