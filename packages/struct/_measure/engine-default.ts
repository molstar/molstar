/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine with its default spec (every registry entry and the default behaviors).

import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';

export async function createEngine() {
  const plugin = new PluginContext(DefaultPluginSpec());
  await plugin.init();
  return plugin;
}
