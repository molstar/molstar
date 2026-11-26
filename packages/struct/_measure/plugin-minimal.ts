/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry with the plugin and its minimal spec (no canvas, no UI), measured by sizes.mjs over `engine-minimal.ts`.
// From the subpaths a minimal host imports (`plugin`, `spec-minimal`): the main entry also exports the default spec,
// whose optional features' lazy chunks would share code with this bundle.

import { createStructPlugin } from '@molstar/struct-plugin/plugin';
import { MinimalStructPluginSpec } from '@molstar/struct-plugin/spec-minimal';

export function createPlugin() {
  return createStructPlugin(MinimalStructPluginSpec());
}
