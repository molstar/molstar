/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas's props by side (`CanvasPropSides`), and another value of every param, for what a file may say of them.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CanvasPropSides } from '../look.js';

type Items = Record<string, any>;

/** The items of `props` of one side, a group's by item. */
export function ofSide(props: object, side: 'look' | 'device', sides: Items = CanvasPropSides): Items {
  const out: Items = {};
  for (const [k, v] of Object.entries(props)) {
    const s = sides[k];
    if (s && typeof s === 'object') out[k] = ofSide(v, side, s);
    else if (s === side) out[k] = v;
  }
  return out;
}

/** A value of `p` in its range that is not `than` (its default), where there is one. */
export function another(p: PD.Any, than: any = p.defaultValue): any {
  switch (p.type) {
    case 'number': {
      const { min = -1, max = 1 } = p;
      return than === max ? min : max;
    }
    case 'boolean':
      return !than;
    case 'color':
      return than === 0x123456 ? 0x654321 : 0x123456;
    case 'select':
      return p.options.map(([v]) => v).find((v) => v !== than) ?? than;
    case 'group':
      return Object.fromEntries(Object.entries(p.params).map(([k, q]) => [k, another(q as PD.Any, than?.[k])]));
    case 'mapped': {
      const name = p.select.options.map(([v]) => v).find((v) => v !== than?.name) ?? than?.name;
      return { name, params: another(p.map(name)) };
    }
    default:
      return than;
  }
}
