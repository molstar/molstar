/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks the session saves and opens (plugin › Canvas › Look and device): the canvas feature's, by engine. Apart
// from the session's own modules so the canvas feature gives them without loading the session's code (it is lazy).

import type { PluginContext } from '@molstar/plugin/context';

/** The looks of a plugin's views as the session keeps them: the look only, never the device's settings. */
export interface SessionLooks {
  /** Each view's look, by view id. */
  read(): Readonly<Record<string, unknown>>;
  apply(view: string, look: unknown): void | Promise<void>;
}

const Looks = new WeakMap<PluginContext, SessionLooks>();

/** The canvas feature gives the looks the session saves and opens; without it, nothing of the canvas is saved. */
export function provideLooks(engine: PluginContext, looks: SessionLooks): () => void {
  Looks.set(engine, looks);
  return () => {
    if (Looks.get(engine) === looks) Looks.delete(engine);
  };
}

export function looksOf(engine: PluginContext): SessionLooks | undefined {
  return Looks.get(engine);
}
