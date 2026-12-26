/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

const Ids = new WeakMap<object, number>();
let next = 1;

/** A number for `data`, its own while it lives: the `contextHash` of a theme made from data its props only name. */
export function contextId(data: object): number {
  let id = Ids.get(data);
  if (id === undefined) Ids.set(data, (id = next++));
  return id;
}
