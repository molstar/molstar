/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin's cold start, bundled and run in a fresh process by `startup.test.ts`: `createStructPlugin` with the
// default spec resolved; prints `{ processMs, createMs, heapMB }`.

import { createStructPlugin } from '../../plugin.js';
import { DefaultStructPluginSpec } from '../../spec-default.js';
import { report } from './report.js';

const t0 = performance.now();
const plugin = await createStructPlugin(DefaultStructPluginSpec());
report(t0, () => plugin.dispose());
