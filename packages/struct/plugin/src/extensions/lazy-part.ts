/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A built-in's lazy engine part (plugin › Engine › Lazy parts): the declarative `engine` shape a feature needs only for
// some runs, registered through a registrar at the first `ensure`, undone at the feature's disposal. A module of its
// own, so it goes with the chunk that uses it (MolViewSpec's), not the feature's stub.

import type { PluginContext } from '@molstar/plugin/context';
import type { EnginePartEngine } from '../engine/spec.js';
import { type EngineRegistration, engineRegistration, registerEngine } from './registrar.js';

/** A built-in's engine part from a chunk of its own, registered at its first use (`lazyEnginePart`). */
export interface LazyEnginePart {
  /** Registers it once, through a registrar; later calls wait for the first; a failure undoes it, a later call retries. */
  ensure(): Promise<void>;
  /** Everything it registered, undone in reverse (the feature's disposal); twice is once; an `ensure` after it fails. */
  undo(): Promise<void>;
}

/**
 * A built-in feature's engine part needed only by some of its runs: loaded and registered through a registrar at the
 * first `ensure`, undone with the feature. An `undo` while it loads wins: what the load registers after it is undone at
 * once. Why: the engine spec carries none of it until a run needs it, and nothing it registered outlives the feature.
 */
export function lazyEnginePart(engine: PluginContext, load: () => Promise<EnginePartEngine>): LazyEnginePart {
  let registration: EngineRegistration | undefined;
  let ready: Promise<void> | undefined;
  let disposed = false;
  const gone = () => new Error('The engine part was disposed');
  return {
    ensure() {
      if (disposed) return Promise.reject(gone());
      ready ??= (async () => {
        const part = await load();
        if (disposed) throw gone();
        const r = engineRegistration(engine);
        registration = r;
        registerEngine(r.registrar, part);
        await r.settled();
        if (disposed) throw gone();
      })().catch(async (e: unknown) => {
        const r = registration;
        registration = undefined;
        ready = undefined;
        await r?.undo();
        throw e;
      });
      return ready;
    },
    async undo() {
      disposed = true;
      const r = registration;
      registration = undefined;
      await r?.undo();
    },
  };
}
