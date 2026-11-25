/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry with the plugin and its minimal spec (no canvas, no UI), measured by sizes.mjs over `engine-minimal.ts`.

import { createStructPlugin, MinimalStructPluginSpec } from '@molstar/struct-plugin';

export function createPlugin() {
  return createStructPlugin(MinimalStructPluginSpec());
}
