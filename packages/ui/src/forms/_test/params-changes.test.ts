/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it, vi } from 'vitest';
import { ParamsFormModel } from '../params-form.js';
import { changesOf, paramAt, parsePath, valueAt, withValueAt } from '../params-paths.js';

const params = {
  opacity: PD.Numeric(1, { min: 0, max: 1, step: 0.1 }),
  name: PD.Text('A'),
  quality: PD.Group({
    samples: PD.Numeric(32),
    detail: PD.Group({ level: PD.Numeric(2), smooth: PD.Boolean(true) }),
  }),
  type: PD.MappedStatic('cartoon', {
    cartoon: PD.Group({ thickness: PD.Numeric(0.2), aspect: PD.Numeric(1) }),
    spacefill: PD.Group({ scale: PD.Numeric(1) }),
  }),
};

describe('paths', () => {
  it('read and write a value through groups and a mapped value’s case', () => {
    const values = PD.getDefaultValues(params);
    const steps = parsePath('type:cartoon/thickness');
    expect(steps).toEqual([{ name: 'type', case: 'cartoon' }, { name: 'thickness' }]);
    expect(valueAt(values, steps)).toBe(0.2);
    const next = withValueAt(values, steps, 0.5);
    expect(valueAt(next, steps)).toBe(0.5);
    expect(valueAt(values, steps)).toBe(0.2);
    // Another case: the path leads nowhere, nothing is written.
    expect(valueAt(values, parsePath('type:spacefill/scale'))).toBeUndefined();
    expect(withValueAt(values, parsePath('type:spacefill/scale'), 3)).toBe(values);
    expect(paramAt(params, parsePath('quality/detail/level'))?.type).toBe('number');
    expect(paramAt(params, parsePath('type:cartoon'))?.type).toBe('group');
    expect(paramAt(params, parsePath('nope'))).toBeUndefined();
  });
});

describe('changes', () => {
  it('lists the params that differ from the defaults, with the rows that hold them', () => {
    const values = {
      ...PD.getDefaultValues(params),
      opacity: 0.5,
      quality: { samples: 32, detail: { level: 3, smooth: true } },
    };
    const c = changesOf(params, values, PD.getDefaultValues(params));
    expect(c.leaves).toEqual(['opacity', 'quality/detail/level']);
    expect([...c.rows].sort()).toEqual(['opacity', 'quality', 'quality/detail', 'quality/detail/level']);
  });

  it('follows a mapped value into its case when the case is the default’s, and counts it whole when it is not', () => {
    const d = PD.getDefaultValues(params);
    const same = changesOf(params, { ...d, type: { name: 'cartoon', params: { thickness: 0.4, aspect: 1 } } }, d);
    expect(same.leaves).toEqual(['type:cartoon/thickness']);
    const other = changesOf(params, { ...d, type: { name: 'spacefill', params: { scale: 1 } } }, d);
    expect(other.leaves).toEqual(['type']);
  });

  it('counts per path, told only when its own count changes', () => {
    const form = new ParamsFormModel(params);
    const all = form.changedCount();
    const detail = form.changedCount('quality');
    const seen = vi.fn();
    detail.subscribe(seen);
    expect(all.value).toBe(0);
    form.set('opacity', 0.5);
    expect(all.value).toBe(1);
    expect(detail.value).toBe(0);
    // Told its value once, and not by an edit elsewhere.
    expect(seen).toHaveBeenCalledTimes(1);
    form.set('quality', { samples: 16, detail: { level: 2, smooth: false } });
    expect(all.value).toBe(3);
    expect(detail.value).toBe(2);
    expect(seen).toHaveBeenCalledTimes(2);
    expect(form.isChanged('quality/detail/smooth').value).toBe(true);
    expect(form.isChanged('quality/detail/level').value).toBe(false);
  });

  it('puts a row, a group or a mapped case’s param back to its default, as an edit', () => {
    const onChange = vi.fn();
    const form = new ParamsFormModel(params, undefined, { onChange });
    form.set('opacity', 0.5);
    form.set('quality', { samples: 16, detail: { level: 5, smooth: false } });
    form.set('type', { name: 'cartoon', params: { thickness: 0.9, aspect: 2 } });
    onChange.mockClear();
    form.useDefault('opacity');
    expect(form.values.value.opacity).toBe(1);
    expect(form.isChanged('opacity').value).toBe(false);
    expect(onChange).toHaveBeenCalledTimes(1);
    expect(onChange.mock.calls[0][1]).toBe('opacity');
    form.useDefault('quality/detail/level');
    expect(form.values.value.quality).toEqual({ samples: 16, detail: { level: 2, smooth: false } });
    form.useDefault('type:cartoon/thickness');
    expect((form.values.value.type as any).params).toEqual({ thickness: 0.2, aspect: 2 });
    form.useDefault('quality');
    expect(form.changedCount('quality').value).toBe(0);
    // Nothing changed: no edit reported.
    onChange.mockClear();
    form.useDefault('opacity');
    expect(onChange).not.toHaveBeenCalled();
  });

  it('writes nothing and reports nothing for a path into a mapped case that is not the current one', () => {
    const onChange = vi.fn();
    const form = new ParamsFormModel(params, undefined, { onChange });
    const before = form.values.value;
    form.setAt('type:spacefill/scale', 3);
    form.useDefault('type:spacefill/scale');
    expect(onChange).not.toHaveBeenCalled();
    expect(form.values.value).toBe(before);
  });
});
