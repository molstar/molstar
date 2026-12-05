/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.api` (plugin › Commands › Typed): generated from the command ids, no second layer. `api.<area>.<camelVerb>`
// runs `<area>.<kebab-verb>` through `plugin.commands.run`, the same checks and results; typed by the table.

import type { StructApi } from './table.js';
import type { StructRunOptions } from './types.js';

type Run = (id: string, args?: object, options?: StructRunOptions) => Promise<unknown>;

const kebab = (name: string) => name.replace(/[A-Z]/g, (c) => `-${c.toLowerCase()}`);

/** The typed helpers over `run`: an area's object made once, a helper per name made on first read. */
export function createApi(run: Run): StructApi {
  const areas = new Map<string, object>();
  const area = (name: string) => {
    let helpers = areas.get(name);
    if (!helpers) {
      const made = new Map<string, unknown>();
      helpers = new Proxy(Object.freeze({}), {
        get(_, fn) {
          if (typeof fn !== 'string' || fn === 'then') return undefined;
          let f = made.get(fn);
          if (!f) {
            const id = `${name}.${kebab(fn)}`;
            f = (args?: object, options?: StructRunOptions) => run(id, args, options);
            made.set(fn, f);
          }
          return f;
        },
      });
      areas.set(name, helpers);
    }
    return helpers;
  };
  return new Proxy(Object.freeze({}), {
    get: (_, name) => (typeof name !== 'string' || name === 'then' ? undefined : area(name)),
  }) as StructApi;
}
