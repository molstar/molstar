/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a session's scene is made of beyond a page's own plugin (plugin › Loading › A scene in a page): a chunk, loaded
// with the first session. Every feature that brings a session's cells or its steps; none that is of a viewer alone (the
// sequence, the keys, the look's menu, the state tree).

import { Animation } from './features/animation/index.js';
import { Audio } from './features/audio/index.js';
import { Clipping } from './features/clipping/index.js';
import { Effects } from './features/effects/index.js';
import { Measurement } from './features/measurement/index.js';
import { Move } from './features/move/index.js';
import { Mvs } from './features/mvs/index.js';
import { Particles } from './features/particles/index.js';
import { Selection } from './features/selection/index.js';
import { Shape } from './features/shape/index.js';
import { Snapshots } from './features/snapshots/index.js';
import { Superposition } from './features/superposition/index.js';
import { Tools } from './features/tools/index.js';
import { Trajectory } from './features/trajectory/index.js';
import { Volume } from './features/volume/index.js';
import { QueryLanguages } from './selection/languages.js';
import type { StructFeature } from './spec.js';

export const SessionFeatures: readonly StructFeature[] = [
  QueryLanguages,
  Selection,
  Tools,
  Measurement,
  Snapshots,
  Audio,
  Trajectory,
  Mvs,
  Volume,
  Effects,
  Animation,
  Particles,
  Shape,
  Clipping,
  Move,
  Superposition,
];
