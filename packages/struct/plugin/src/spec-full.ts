/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Every built-in feature with the canvas a composition gives (plugin › Composition, Built-in features): a module apart
// from the default spec (`spec-default.ts`, which gives one with every part in the start) and the minimal one.

import { Camera } from './features/camera/index.js';
import { Canvas } from './features/canvas/index.js';
import { Export } from './features/export/index.js';
import { ExportFiles } from './features/export/files.js';
import { Component } from './features/component/index.js';
import { Core } from './features/core/index.js';
import { Security } from './features/security/index.js';
import { Settings } from './features/settings/index.js';
import { Data } from './features/data/index.js';
import { Look } from './features/look/index.js';
import { LookMenu } from './features/look/menu.js';
import { Representation } from './features/representation/index.js';
import { Scene } from './features/scene/index.js';
import { Structure } from './features/structure/index.js';
import { Focus } from './features/focus/index.js';
import { Hover } from './features/hover/index.js';
import { Keys } from './features/keys/index.js';
import { Measurement } from './features/measurement/index.js';
import { Selection } from './features/selection/index.js';
import { Tools } from './features/tools/index.js';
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
import { Animation } from './features/animation/index.js';
import { Effects } from './features/effects/index.js';
import { Particles } from './features/particles/index.js';
import type { StructFeature, StructPluginSpec } from './spec.js';

/**
 * Everything built in, the canvas and the sequence as given: how a composition picks the canvas's parts (plugin › Canvas ›
 * Parts) and the sequence's (plugin › Sequence › Parts) without reaching the default's. Not given, each has none.
 */
export function FullStructPluginSpec(
  canvas: StructFeature = Canvas,
  sequence: StructFeature = Sequence,
): StructPluginSpec {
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
      canvas,
      Camera,
      Export,
      QueryLanguages,
      Selection,
      Focus,
      Tools,
      Measurement,
      Session,
      Snapshots,
      ExportFiles,
      Audio,
      Look,
      LookMenu,
      DataLoads,
      Trajectory,
      Mvs,
      Volume,
      Effects,
      Animation,
      Particles,
      sequence,
      Hover,
      Keys,
      Shape,
      Clipping,
      Move,
      Superposition,
      StateTree,
    ],
    extensions: [],
  };
}
