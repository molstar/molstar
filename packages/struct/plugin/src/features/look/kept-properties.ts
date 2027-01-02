/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// A structure's custom properties while a run that waits for its turn attaches others (plugin › Commands › Runner,
// Before the lane): what is drawn, and a run stopped before its turn, leave them as they were.

import type { Structure } from '@molstar/model/model/structure';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';

/** What holds property values, by name: a structure's own, its root's, its models'. */
type Store = Record<string, unknown>;

/** A property's value (`CustomProperty.Container`), replaced whole when it is attached again; anything else is a cache. */
const isValue = (v: unknown) => typeof v === 'object' && v !== null && 'props' in v && 'data' in v;

/** The value a run's turn gave a property: what one attached meanwhile goes back to. */
const Taken = new WeakMap<Store, Map<string, unknown>>();

export interface KeptProperties {
  /** What was attached since is set aside, the values before it are back. */
  setAside(): void;
  /** What was set aside is the structure's. */
  take(): void;
  /** The values before are back, where nothing newer is there. */
  putBack(): void;
}

export function keepProperties(structure: Structure): KeptProperties {
  const stores = [
    structure.currentPropertyData,
    structure.root.currentPropertyData,
    ...structure.models.flatMap((m) => [CustomModelProperty.perModelData(m), m._dynamicPropertyData]),
  ] as Store[];
  const before = [...new Set(stores)].map((store) => ({ store, values: { ...store } }));
  const changed: { store: Store; name: string; was: unknown; is: unknown }[] = [];
  const put = (store: Store, name: string, value: unknown) => {
    if (value === undefined) delete store[name];
    else store[name] = value;
  };
  return {
    setAside() {
      for (const { store, values } of before)
        for (const [name, is] of Object.entries(store)) {
          if (is === values[name] || !isValue(is)) continue;
          const taken = Taken.get(store);
          const was = taken?.has(name) ? taken.get(name) : values[name];
          if (is === was) continue;
          changed.push({ store, name, was, is });
          put(store, name, was);
        }
    },
    take() {
      for (const c of changed) {
        c.was = c.store[c.name];
        put(c.store, c.name, c.is);
        const taken = Taken.get(c.store) ?? new Map<string, unknown>();
        Taken.set(c.store, taken.set(c.name, c.is));
      }
    },
    putBack() {
      for (const c of changed)
        if (c.store[c.name] === c.is) {
          put(c.store, c.name, c.was);
          Taken.get(c.store)?.delete(c.name);
        }
    },
  };
}
