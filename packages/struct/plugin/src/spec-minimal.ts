/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The minimal spec in a module of its own (plugin › Composition, Built-in features): it imports only the minimal
// features, so a bundle that composes it (`@molstar/struct-plugin`, the root) never reaches the default spec's
// optional features and their lazy chunks.

import { Camera } from './features/camera/index.js';
import { Canvas } from './features/canvas/index.js';
import { AntialiasingPart } from './features/canvas/parts/antialiasing.js';
import { MultiSamplePart } from './features/canvas/parts/multi-sample.js';
import { Component } from './features/component/index.js';
import { Core } from './features/core/index.js';
import { Data } from './features/data/index.js';
import { DataLoads } from './features/data-loads/index.js';
import { Export } from './features/export/index.js';
import { Look } from './features/look/index.js';
import { Representation } from './features/representation/index.js';
import { Scene } from './features/scene/index.js';
import { Security } from './features/security/index.js';
import { Settings } from './features/settings/index.js';
import { Structure } from './features/structure/index.js';
import { Session } from './session/index.js';
import type { StructPluginSpec } from './spec.js';

/**
 * What loads and draws a structure with nothing optional; of the canvas's parts, those that smooth the edges (plugin ›
 * Canvas › Parts). The areas' minimal features join it at their merges.
 */
export function MinimalStructPluginSpec(): StructPluginSpec {
  // the read policy wraps the assets port and the settings are always there (plugin › Composition, Built-in features)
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
      Canvas.with({ parts: [AntialiasingPart, MultiSamplePart] }),
      Camera,
      Export,
      Session,
      Look.with({ wrapped: false }),
      DataLoads,
    ],
  };
}
