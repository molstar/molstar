/**
 * Copyright (c) 2019-2027 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CustomPropertyDescriptor } from '@molstar/model/model/custom-property';
import { IntAdjacencyGraph } from '@molstar/core/math/graph';
import type { Column } from '@molstar/core/data/db';
import { FormatPropertyProvider } from '../../common/property.js';
import { BondType } from '@molstar/model/model/structure/model/types';
import type { AtomRow, Model } from '@molstar/model/model/structure';

export type IndexPairsProps = {
  readonly key: ArrayLike<number>;
  readonly operatorA: ArrayLike<number>;
  readonly operatorB: ArrayLike<number>;
  readonly order: ArrayLike<number>;
  readonly distance: ArrayLike<number>;
  readonly flag: ArrayLike<BondType.Flag>;
};
export type IndexPairs = IntAdjacencyGraph<AtomRow, IndexPairsProps>;
export type IndexPairBonds = {
  /** Of atoms by their rows in the model (`Model.getAtomRows`), not their places in its hierarchy */
  bonds: IndexPairs;
  /** Distance in Angstrom. If negative, element-based threshold is used. */
  maxDistance: number;
  /** Can be cached in `ElementSetIntraBondCache` */
  cacheable: boolean;
  /** Has operatorA & operatorB set for each bond */
  hasOperators: boolean;
  /** Bonds with same operator grouped together */
  bySameOperator: Map<number, ArrayLike<number>>;
};

function getGraph(
  indexA: ArrayLike<AtomRow>,
  indexB: ArrayLike<AtomRow>,
  props: Partial<IndexPairsProps>,
  count: number,
): IndexPairs {
  const builder = new IntAdjacencyGraph.EdgeBuilder(count, indexA, indexB);
  // Typed arrays: two slots a bond, so a plain array's 8 bytes a slot were most of the graph (perf-audit 04/P9).
  // Operators are integer keys, flags fit 16 bits (`BondType.Flag`); distances stay exact in Float64.
  const key = new Int32Array(builder.slotCount);
  const operatorA = new Int32Array(builder.slotCount);
  const operatorB = new Int32Array(builder.slotCount);
  const order = new Int8Array(builder.slotCount);
  const distance = new Float64Array(builder.slotCount);
  const flag = new Uint16Array(builder.slotCount);
  for (let i = 0, _i = builder.edgeCount; i < _i; i++) {
    builder.addNextEdge();
    builder.assignProperty(key, props.key ? props.key[i] : -1);
    builder.assignDirectedProperty(
      operatorA,
      props.operatorA ? props.operatorA[i] : -1,
      operatorB,
      props.operatorB ? props.operatorB[i] : -1,
    );
    builder.assignProperty(order, props.order ? props.order[i] : 1);
    builder.assignProperty(distance, props.distance ? props.distance[i] : -1);
    builder.assignProperty(flag, props.flag ? props.flag[i] : BondType.Flag.Covalent);
  }

  return builder.createGraph({ key, operatorA, operatorB, order, distance, flag });
}

export namespace IndexPairBonds {
  export const Descriptor: CustomPropertyDescriptor = {
    name: 'index_pair_bonds',
  };

  export const Provider = FormatPropertyProvider.create<IndexPairBonds>(Descriptor, { asDynamic: true });

  /**
   * Stored in typed arrays: `key`, `operatorA` and `operatorB` must be int32 (-1 or missing: none), `flag` fits 16 bits
   * (`BondType.Flag`), `order` 8 bits; `distance` is kept as given.
   */
  export type Data = {
    pairs: {
      /** By rows in the model, from 0 (`Model.getAtomRows`) */
      indexA: Column<number>;
      indexB: Column<number>;
      key?: Column<number>;
      /** Operator key for indexA. Used in bond computation. */
      operatorA?: Column<number>;
      /** Operator key for indexB. Used in bond computation. */
      operatorB?: Column<number>;
      order?: Column<number>;
      /**
       * Useful for bonds in periodic cells. That is, only bonds within the given
       * distance are added. This allows for bond between periodic image but
       * avoids unwanted bonds with wrong distances. If negative, test using the
       * `maxDistance` option from `Props`.
       */
      distance?: Column<number>;
      flag?: Column<BondType.Flag>;
    };
    count: number;
  };

  export const DefaultProps = {
    /**
     * If negative, test using element-based threshold, otherwise distance in Angstrom.
     *
     * This option exists to handle bonds in periodic cells. For systems that are
     * made from beads (as opposed to atomic elements), set to a specific distance.
     *
     * Note that `Data` has a `distance` field which allows specifying a distance
     * for each bond individually which takes precedence over this option.
     */
    maxDistance: -1,
    /** Can be cached in `ElementSetIntraBondCache` */
    cacheable: true,
  };
  export type Props = typeof DefaultProps;

  /**
   * Whether `to`, a frame with the atoms of `from`, lists bonds of its own: those of a structure on `from` are not its
   * bonds. A frame without a list keeps them.
   */
  export function hasOwn(from: Model, to: Model): boolean {
    const bonds = Provider.get(to);
    // TODO: check the actual indices instead of just reference equality?
    return !!bonds && bonds !== Provider.get(from);
  }

  export function fromData(data: Data, props: Partial<Props> = {}): IndexPairBonds {
    const p = { ...DefaultProps, ...props };
    const { pairs, count } = data;
    const indexA = pairs.indexA.toArray() as ArrayLike<AtomRow>;
    const indexB = pairs.indexB.toArray() as ArrayLike<AtomRow>;
    const key = pairs.key && pairs.key.toArray();
    const operatorA = pairs.operatorA && pairs.operatorA.toArray();
    const operatorB = pairs.operatorB && pairs.operatorB.toArray();
    const order = pairs.order && pairs.order.toArray();
    const distance = pairs.distance && pairs.distance.toArray();
    const flag = pairs.flag && pairs.flag.toArray();

    let hasOperators = false;
    if (operatorA && operatorB) {
      hasOperators = true;
      for (let i = 0, il = operatorA.length; i < il; ++i) {
        if (operatorA[i] === -1 || operatorB[i] === -1) {
          hasOperators = false;
          break;
        }
      }
    }

    const bonds = getGraph(indexA, indexB, { key, operatorA, operatorB, order, distance, flag }, count);

    const bySameOperator = new Map<number, number[]>();
    if (hasOperators) {
      const { operatorA, operatorB } = bonds.edgeProps;
      for (let i = 0, il = operatorA.length; i < il; ++i) {
        if (operatorA[i] === operatorB[i]) {
          const op = operatorA[i];
          if (bySameOperator.has(op)) bySameOperator.get(op)!.push(i);
          else bySameOperator.set(op, [i]);
        }
      }
    }

    return {
      bonds,
      maxDistance: p.maxDistance,
      cacheable: p.cacheable,
      hasOperators,
      bySameOperator,
    };
  }

  /**
   * Like `getEdgeIndex` but taking `edgeProps.operatorA` and `edgeProps.operatorB` into account. `i` and `j` are rows of
   * the model (`Model.getAtomRows`), as all of the bonds' atoms.
   */
  export function getEdgeIndexForOperators(
    bonds: IndexPairs,
    i: AtomRow,
    j: AtomRow,
    opI: number,
    opJ: number,
  ): number {
    let a, b, opA, opB;
    if (i < j) {
      a = i;
      b = j;
      opA = opI;
      opB = opJ;
    } else {
      a = j;
      b = i;
      opA = opJ;
      opB = opI;
    }
    for (let t = bonds.offset[a], _t = bonds.offset[a + 1]; t < _t; t++) {
      if (bonds.b[t] === b && bonds.edgeProps.operatorA[t] === opA && bonds.edgeProps.operatorB[t] === opB) return t;
    }
    return -1;
  }
}
