/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { getSharedSerial } from '@molstar/core/util/array';
import { type ValueBox, ValueCell } from '@molstar/core/util/value-cell';

/** `0, 1, ..., count - 1` as a cell's box, its array made where read */
class SerialBox implements ValueBox<Uint32Array> {
  readonly metadata = undefined as never;
  private array: Uint32Array | undefined;

  constructor(
    readonly id: number,
    readonly version: number,
    readonly count: number,
  ) {}

  /** a view of the serial array all share (`getSharedSerial`), read only */
  get value() {
    return (this.array ??= getSharedSerial(this.count));
  }
}

type InstanceCell = ValueCell<Uint32Array>;

const NoInstances = new Uint32Array(0);

/**
 * The instances of an object's rows (`aInstance`) in their own order, row `i` instance `i`: known without an array of
 * them, which is made only where the cell's value is read (a vertex input, WebGL's instance data). Why: 4 B a row an
 * object, and the merged object's again, that nothing reads where the GPU culls (tens of millions of instances)
 */
export namespace SerialInstances {
  export function create(count: number): InstanceCell {
    return update(ValueCell.create(NoInstances), count);
  }

  export function update(cell: InstanceCell, count: number): InstanceCell {
    return ValueCell.set(cell, new SerialBox(cell.ref.id, cell.ref.version + 1, count));
  }

  /** The count of `cell`'s instances where they are in their own order, else undefined; reads no value */
  export function getCount(cell: ValueCell<unknown>): number | undefined {
    return cell.ref instanceof SerialBox ? cell.ref.count : undefined;
  }

  /** Whether `cell`'s instances are in their own order; reads no value */
  export function is(cell: ValueCell<unknown>): boolean {
    return cell.ref instanceof SerialBox;
  }

  /** `cell`'s instances where they are in another order than their own, else undefined */
  export function getOrder(cell: ValueCell<unknown>): Uint32Array | undefined {
    return is(cell) ? undefined : (cell.ref.value as Uint32Array);
  }
}
