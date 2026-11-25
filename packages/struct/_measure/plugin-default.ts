/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry with the plugin and its default spec (no canvas, no UI), measured by sizes.mjs over `engine-default.ts`.

import { createStructPlugin, DefaultStructPluginSpec } from '@molstar/struct-plugin';

export function createPlugin() {
  return createStructPlugin(DefaultStructPluginSpec());
}
