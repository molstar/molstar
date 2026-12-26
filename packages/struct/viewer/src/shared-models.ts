/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What two panels of one plugin share (viewer › Hosts › Panels alone, What panels share): a picked row, a view's model. The
// host's, never a view's, so a panel mounted again finds it as it was.

export interface SharedModels {
  /** The one model of this `id`, made at its first use; its `dispose` runs with the host's. */
  of<T extends object>(id: string, make: () => T): T;
  dispose(): void;
}

export function sharedModels(): SharedModels {
  const all = new Map<string, object>();
  return {
    of<T extends object>(id: string, make: () => T): T {
      let m = all.get(id);
      if (!m) all.set(id, (m = make()));
      return m as T;
    },
    dispose() {
      const made = [...all.values()].reverse();
      all.clear();
      for (const m of made) (m as { dispose?(): void }).dispose?.();
    },
  };
}
