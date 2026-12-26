/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The archives a session's story is of (plugin › Session › Archive): held by the MolViewSpec feature, by engine. Apart
// from the session's own modules so that the feature gives it without loading the session's code (it is lazy).

import type { PluginContext } from '@molstar/engine/context';

export interface SessionArchives {
  /** Holds files by their addresses in their archives (`arcp:`), until the returned function is called and nothing names them. */
  hold(files: ReadonlyMap<string, File>): Promise<() => void>;
}

const Archives = new WeakMap<PluginContext, SessionArchives>();

export function provideArchives(engine: PluginContext, archives: SessionArchives): () => void {
  Archives.set(engine, archives);
  return () => {
    if (Archives.get(engine) === archives) Archives.delete(engine);
  };
}

export const archivesPortOf = (engine: PluginContext) => Archives.get(engine);
