/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/default` (plugin › The plugin, Names): the default spec and every built-in feature, the
// optional ones only here. Apart from the root so a host that composes the minimal spec never reaches the optional
// features and the code their lazy chunks share (plugin › Composition, Built-in features).

export {
  Audio,
  Camera,
  Canvas,
  Clipping,
  Component,
  Core,
  Data,
  DataLoads,
  DefaultStructPluginSpec,
  Export,
  Focus,
  Hover,
  Keys,
  Look,
  Measurement,
  Move,
  Mvs,
  Particles,
  QueryLanguages,
  Representation,
  Scene,
  Security,
  Selection,
  Sequence,
  Session,
  Settings,
  Shape,
  Snapshots,
  StateTree,
  Structure,
  Superposition,
  Trajectory,
  Volume,
} from './spec-default.js';
