/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The default spec (plugin › Composition, Built-in features): every built-in feature, a module apart from the spec's
// types and helpers (`spec.ts`) and the minimal spec (`spec-minimal.ts`), so a bundle that composes only the minimal
// spec never reaches the optional features and their lazy chunks. `@molstar/struct-plugin/default` exports it.

import { Camera } from './features/camera/index.js';
import { Canvas } from './features/canvas/index.js';
import { Export } from './features/export/index.js';
import { Component } from './features/component/index.js';
import { Core } from './features/core/index.js';
import { Security } from './features/security/index.js';
import { Settings } from './features/settings/index.js';
import { Data } from './features/data/index.js';
import { Look } from './features/look/index.js';
import { Representation } from './features/representation/index.js';
import { Scene } from './features/scene/index.js';
import { Structure } from './features/structure/index.js';
import { Focus } from './features/focus/index.js';
import { Hover } from './features/hover/index.js';
import { Keys } from './features/keys/index.js';
import { Measurement } from './features/measurement/index.js';
import { Selection } from './features/selection/index.js';
import { QueryLanguages } from './selection/languages.js';
import { Snapshots } from './features/snapshots/index.js';
import { Audio } from './features/audio/index.js';
import { Session } from './session/index.js';
import { DataLoads } from './features/data-loads/index.js';
import { Trajectory } from './features/trajectory/index.js';
import { Mvs } from './features/mvs/index.js';
import { Sequence } from './features/sequence/index.js';
// the tools' features (shapes, clipping, move, superposition, the state tree)
import { Clipping } from './features/clipping/index.js';
import { Move } from './features/move/index.js';
import { Shape } from './features/shape/index.js';
import { StateTree } from './features/state-tree/index.js';
import { Superposition } from './features/superposition/index.js';
import { Volume } from './features/volume/index.js';
import { Particles } from './features/particles/index.js';
import type { StructPluginSpec } from './spec.js';

/** Everything built in. The areas' features join this list at their merges. */
export function DefaultStructPluginSpec(): StructPluginSpec {
  return {
    features: [
      Core,
      Security,
      Settings,
      Data,
      Scene,
      Structure,
      Component,
      Representation,
      Canvas,
      Camera,
      Export,
      QueryLanguages,
      Selection,
      Focus,
      Measurement,
      Session,
      Snapshots,
      Audio,
      Look,
      DataLoads,
      Trajectory,
      Mvs,
      Volume,
      Particles,
      Sequence,
      Hover,
      Keys,
      Shape,
      Clipping,
      Superposition,
      StateTree,
    ],
    extensions: [],
  };
}

// what `@molstar/struct-plugin/default` (`default.ts`) re-exports
export { Audio, Camera, Canvas, Component, Core, Data, DataLoads, Export, Focus, Hover, Keys, Look, Measurement, Mvs };
export {
  QueryLanguages,
  Representation,
  Scene,
  Security,
  Selection,
  Sequence,
  Session,
  Settings,
  Snapshots,
  Structure,
};
// Move is opt-in (F-MOVE-1): a host adds it beside Shape
export { Clipping, Move, Shape, StateTree, Superposition };
export { Particles, Trajectory, Volume };
