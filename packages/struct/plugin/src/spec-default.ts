/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The default spec (plugin › Composition, Built-in features): every built-in feature (`spec-full.ts`) and every canvas
// part in the start, a module apart from the spec's types and helpers (`spec.ts`) and the minimal spec
// (`spec-minimal.ts`), so a bundle that composes only the minimal spec never reaches the optional features and their
// lazy chunks. `@molstar/struct-plugin/default` exports it.

import { Canvas } from './features/canvas/index.js';
import { AllBackends } from './features/canvas/backends/all.js';
import { AllCanvasParts } from './features/canvas/parts/all.js';
import type { StructPluginSpec } from './spec.js';
import { FullStructPluginSpec } from './spec-full.js';

/** Everything built in, nothing of the canvas lazy. */
export function DefaultStructPluginSpec(): StructPluginSpec {
  return FullStructPluginSpec(Canvas.with({ parts: AllCanvasParts, backends: AllBackends }));
}
