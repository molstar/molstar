/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry with the engine and the minimal spec only (no canvas, no UI), measured by sizes.mjs, with the default spec in `engine-default.ts`.

import { PluginContext } from '@molstar/plugin/context';
import { MinimalEngineSpec } from './engine-spec.js';

export async function createEngine() {
  const plugin = new PluginContext(MinimalEngineSpec());
  await plugin.init();
  return plugin;
}
