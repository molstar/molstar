/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util/value-cell';
import { getInstanceRows } from '@molstar/graphics/geo/geometry/transform-data';
import { SerialInstances } from '@molstar/graphics/gl/serial-instances';

describe('SerialInstances', () => {
  it('is 0 to n - 1 where read, the same array each time', () => {
    const cell = SerialInstances.create(4);
    expect(Array.from(cell.ref.value)).toEqual([0, 1, 2, 3]);
    expect(cell.ref.value).toBe(cell.ref.value);
  });

  it('is known without an array of them', () => {
    // more than an array can ever hold: reading it throws (2 ** 40 is given its terabytes on a Mac, and filled)
    const n = Number.MAX_SAFE_INTEGER;
    const cell = SerialInstances.create(n);
    expect(SerialInstances.is(cell)).toBe(true);
    expect(SerialInstances.getCount(cell)).toBe(n);
    expect(SerialInstances.getOrder(cell)).toBeUndefined();
    expect(getInstanceRows({ aInstance: cell, instanceCount: ValueCell.create(n) })).toBeUndefined();
    expect(() => cell.ref.value).toThrow(RangeError);
  });

  it('is a change of its cell, another value an order', () => {
    const cell = SerialInstances.create(3);
    const { id, version } = cell.ref;
    const observer = { changed: false };
    ValueCell.observe(cell, observer);
    SerialInstances.update(cell, 5);
    expect([cell.ref.id, cell.ref.version, observer.changed]).toEqual([id, version + 1, true]);
    const order = Uint32Array.of(1, 0);
    ValueCell.update(cell, order);
    expect(cell.ref.version).toBe(version + 2);
    expect(SerialInstances.is(cell)).toBe(false);
    expect(SerialInstances.getCount(cell)).toBeUndefined();
    expect(SerialInstances.getOrder(cell)).toBe(order);
  });
});
