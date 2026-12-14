/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { type ComputeContext, KernelCode, type KernelSchema } from '../../compute.js';
import { DefineSpec, UniformSpec } from '../../renderable/schema.js';
import { KeptKernels } from '../kept-kernels.js';

const Schema: KernelSchema = {
  uCount: UniformSpec('i'),
  dMode: DefineSpec('string', ['a', 'b']),
};
const Code = KernelCode('kept-test', [64]);
const Other = KernelCode('kept-other', [64]);

/** a context recording the kernels it creates: their values and calls */
function createContext() {
  const created: { values: { [k: string]: ValueCell<any> }; updates: number; destroyed: boolean }[] = [];
  const compute = {
    createKernel: (_code: KernelCode, _schema: KernelSchema, values: { [k: string]: ValueCell<any> }) => {
      const record = { values, updates: 0, destroyed: false };
      created.push(record);
      return {
        update: () => {
          record.updates += 1;
        },
        dispatch: () => {},
        dispatchIndirect: () => {},
        getByteCount: () => 0,
        destroy: () => {
          record.destroyed = true;
        },
      };
    },
  } as unknown as ComputeContext;
  return { compute, created };
}

const values = (count: number, mode: string) => ({ uCount: ValueCell.create(count), dMode: ValueCell.create(mode) });

describe('KeptKernels', () => {
  it('keeps a kernel per call site, its own cells taking the values of each computation', () => {
    const { compute, created } = createContext();
    const kept = new KeptKernels();
    const first = kept.get(compute, 'a', Code, Schema, values(1, 'a'));
    const again = kept.get(compute, 'a', Code, Schema, values(2, 'a'));
    expect(again).toBe(first);
    expect(created.length).toBe(1);
    expect(created[0].values.uCount.ref.value).toBe(2);
    // the same values: the cells not updated (bind groups and uniforms as they were)
    const version = created[0].values.uCount.ref.version;
    kept.get(compute, 'a', Code, Schema, values(2, 'a'));
    expect(created[0].values.uCount.ref.version).toBe(version);
    expect(created[0].updates).toBe(0);
    // another call site of the same code: a kernel of its own
    expect(kept.get(compute, 'b', Code, Schema, values(1, 'a'))).not.toBe(first);
    expect(created.length).toBe(2);
  });

  it('applies changed defines, and creates the kernel again for other code at a call site', () => {
    const { compute, created } = createContext();
    const kept = new KeptKernels();
    kept.get(compute, 'a', Code, Schema, values(1, 'a'));
    kept.get(compute, 'a', Code, Schema, values(1, 'b'));
    expect(created[0].updates).toBe(1);
    kept.get(compute, 'a', Other, Schema, values(1, 'b'));
    expect(created.length).toBe(2);
    expect(created[0].destroyed).toBe(true);
  });

  it('drops the kernels of another context, and destroys its own', () => {
    const a = createContext();
    const b = createContext();
    const kept = new KeptKernels();
    kept.get(a.compute, 'a', Code, Schema, values(1, 'a'));
    kept.get(b.compute, 'a', Code, Schema, values(1, 'a'));
    expect(a.created[0].destroyed).toBe(true);
    expect(b.created.length).toBe(1);
    kept.destroy();
    expect(b.created[0].destroyed).toBe(true);
  });

  it('creates the kernel again for values of other names at a call site', () => {
    const { compute, created } = createContext();
    const kept = new KeptKernels();
    kept.get(compute, 'a', Code, Schema, values(1, 'a'));
    // another input's schema: a value the kept kernel has no cell of
    const other = { uCount: ValueCell.create(1), dMode: ValueCell.create('a'), uExtra: ValueCell.create(3) };
    kept.get(compute, 'a', Code, { ...Schema, uExtra: Schema.uCount }, other);
    expect(created.length).toBe(2);
    expect(created[0].destroyed).toBe(true);
    expect(created[1].values.uExtra.ref.value).toBe(3);
    // and back, with fewer
    kept.get(compute, 'a', Code, Schema, values(1, 'a'));
    expect(created.length).toBe(3);
    expect(created[1].destroyed).toBe(true);
  });
});
