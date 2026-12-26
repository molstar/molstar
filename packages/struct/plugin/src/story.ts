/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/story`: what a page that tells a story is made of (plugin › Composition, A story). The scene is
// the story's: no Selection, no Focus and no Measure, so that a click on an atom changes nothing; the pointer still
// says what is under it, and what the story gave a click or a link works.

import { DefaultBindings } from './events/bindings.js';
import { Canvas } from './features/canvas/index.js';
import { SceneCanvasParts } from './features/canvas/parts/scene.js';
import { Hover } from './features/hover/index.js';
import { Mvs } from './features/mvs/index.js';
import { Snapshots } from './features/snapshots/index.js';
import { MinimalStructPluginSpec } from './spec-minimal.js';
import type { StructPluginSpec } from './spec.js';

/** Each default binding, off (a table is laid over the defaults, so an empty one changes nothing). */
const NoBindings = Object.fromEntries(Object.keys(DefaultBindings).map((key) => [key, null]));

/** The minimal plugin with every canvas part, the pointer's names, MolViewSpec and the steps. */
export function StoryPluginSpec(): StructPluginSpec {
  const canvas = Canvas.with({ parts: SceneCanvasParts });
  const minimal = MinimalStructPluginSpec().features.map((f) => (f.id === canvas.id ? canvas : f));
  return {
    features: [...minimal, Hover, Snapshots, Mvs],
    // no gesture runs a command: a press beside the molecule would reset the camera that the story set
    overrides: { 'core.behavior.pointer-bindings': { params: { table: NoBindings } } },
  };
}
