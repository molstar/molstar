/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { getStatsDisplayOn } from '@molstar/graphics/canvas3d/helper/stats-display';
import type { PluginContext } from '@molstar/engine/context';

/**
 * The canvas's on-screen display of frame times and memory (`Canvas3DProps.stats`, for development) on or off: what the
 * Viewer's `stats=1` URL option sets. Nothing without a canvas
 */
export function setCanvasStats(plugin: PluginContext, on: boolean) {
  plugin.canvas3d?.setProps({ stats: on ? getStatsDisplayOn() : { name: 'off', params: {} } });
}
