/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A stub command's run (plugin › Extensions › Lazy): its extension loaded first, then the run; one outcome, the loaded
// command's. Its declared params are checked before anything loads, as a loaded command's are.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { checkArgs } from '@molstar/ui/commands/validate';
import type { CommandManager } from '@molstar/ui/commands/manager';
import type { ExtensionHost } from './host.js';

/** `manager.run` that loads a stub's extension before running it. */
export function runLoadingStubs<Ctx>(
  manager: CommandManager<Ctx>,
  context: { readonly value: Ctx },
  host: () => ExtensionHost | undefined,
): CommandManager<Ctx>['run'] {
  const run = manager.run.bind(manager);
  return async (id, args, o) => {
    const ext = host();
    const owner = ext?.stubOwner(id);
    if (owner !== undefined) {
      const params = manager.get(id)?.params?.(context.value, args as never) as PD.Params | undefined;
      const problem = params && checkArgs(params, args ?? {});
      if (problem) return { ok: false, code: 'invalid', ...problem };
      const r = await ext!.load(owner);
      if (!r.ok) return { ok: false, code: 'failed', message: r.message, detail: { message: r.message, code: r.code } };
    }
    return run(id, args, o);
  };
}
