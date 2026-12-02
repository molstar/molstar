/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bare engine's cold start, bundled and run in a fresh process by `startup.test.ts`: the engine spec the default
// composition makes, created and `init()` resolved; prints `{ processMs, createMs, heapMB }`.

import { composeEngineSpec, createEngine } from '../../engine/spec.js';
import { isLazy, type StructFeature } from '../../spec.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { report } from './report.js';

const t0 = performance.now();
const parts = DefaultStructPluginSpec().features.filter((p): p is StructFeature => !isLazy(p));
const engine = await createEngine(composeEngineSpec(parts).spec);
report(t0, () => engine.dispose());
