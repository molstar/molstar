/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Column } from '@molstar/core/data/db';
import type { AtomRow } from '@molstar/model/model/structure/model/indexing';

/**
 * The row of the atom with an id, undefined where no atom has it; the last one's where ids repeat. Ids are any numbers
 * or names, in any order: a writer keeps those of atoms it dropped, or sorts the atoms and not their ids. `rows` are
 * those of the ids' atoms where the ids are not in the file's order.
 */
export function atomRowsById<T extends number | string>(
  ids: Column<T>,
  rows?: ArrayLike<AtomRow>,
): (id: T) => AtomRow | undefined {
  const count = ids.rowCount;
  const rowAt = (i: number) => (rows ? rows[i] : (i as AtomRow));

  // most files: one after the other
  const first = count > 0 ? ids.value(0) : undefined;
  if (typeof first === 'number') {
    let i = 1;
    while (i < count && ids.value(i) === first + i) i++;
    if (i === count) {
      return (id) => {
        const k = (id as number) - first;
        return k >= 0 && k < count ? rowAt(k) : undefined;
      };
    }
  }

  const byId = new Map<T, AtomRow>();
  for (let i = 0; i < count; i++) byId.set(ids.value(i), rowAt(i));
  return (id) => byId.get(id);
}

/**
 * The rows of the atoms that bonds name by id (`IndexPairBonds.Data`). A bond that names an atom the file does not have
 * is dropped: `bonds` are then the ones kept, undefined when all are.
 */
export function bondAtomRows<T extends number | string>(ids: Column<T>, idsA: Column<T>, idsB: Column<T>) {
  const rowOf = atomRowsById(ids);
  const bondCount = idsA.rowCount;
  const a = new Int32Array(bondCount);
  const b = new Int32Array(bondCount);
  const kept = new Int32Array(bondCount);
  let count = 0;
  for (let i = 0; i < bondCount; i++) {
    const rowA = rowOf(idsA.value(i));
    const rowB = rowOf(idsB.value(i));
    if (rowA === undefined || rowB === undefined) continue;
    a[count] = rowA;
    b[count] = rowB;
    kept[count++] = i;
  }
  const all = count === bondCount;
  return {
    indexA: Column.ofIntArray(all ? a : a.slice(0, count)),
    indexB: Column.ofIntArray(all ? b : b.slice(0, count)),
    bonds: all ? undefined : kept.slice(0, count),
  };
}
