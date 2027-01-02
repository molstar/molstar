/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { hashFnv32a } from '@molstar/core/data/util/hash-functions';
import type { Structure } from '@molstar/model/model/structure';
import type { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';

const Ids = new WeakMap<object, number>();
let next = 1;

/** A number for `data`, its own while it lives: the `contextHash` of a theme made from data its props only name. */
export function contextId(data: object): number {
  let id = Ids.get(data);
  if (id === undefined) Ids.set(data, (id = next++));
  return id;
}

/**
 * The `contextHash` of a theme made from a property of a structure's models: other for another model's values or ones read
 * again, the same for models that share them (the frames of a trajectory).
 */
export function modelPropertyHash(
  structure: Structure | undefined,
  provider: CustomModelProperty.Provider<any, any>,
): number {
  if (!structure) return -1;
  return hashFnv32a(
    structure.models.map((model) => {
      const { value } = provider.get(model);
      return value === undefined ? -1 : contextId(value);
    }),
  );
}
