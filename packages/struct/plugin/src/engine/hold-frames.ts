/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin, StructPluginInternals } from '../plugin-types.js';

/** The last frame stays drawn until `until` settles (at most a second): a change made in steps is drawn once whole. */
export function holdFrames(plugin: StructPlugin, until: Promise<unknown>): void {
  (plugin as StructPluginInternals).host.engine.canvas3d?.holdFrames(until);
}
