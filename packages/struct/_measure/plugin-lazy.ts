/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bundle entry with the plugin, every built-in feature and every canvas part as its lazy loader (no canvas, no UI),
// measured by sizes.mjs over `engine-default.ts`: under the default entry by the parts' code.

import { Canvas, createStructPlugin } from '@molstar/struct-plugin';
import { AllLazyCanvasParts } from '@molstar/struct-plugin/features/canvas/parts/lazy';
import { FullStructPluginSpec } from '@molstar/struct-plugin/spec-full';

export function createPlugin() {
  return createStructPlugin(FullStructPluginSpec(Canvas.with({ parts: AllLazyCanvasParts })));
}
