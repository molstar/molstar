/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag medium

// The image path on the native GL backend (`pnpm test:native -- medium|heavy packages/struct/plugin/src/features/export`):
// skipped without `gl` (`pnpm native:install`). The cases are `image-cases.ts`'s; the WebGPU file runs them on Dawn.

import { createRequire } from 'node:module';
import { afterAll } from 'vitest';
import { imageCases, peaks, seams, timings } from './image-cases.js';

const require = createRequire(import.meta.url);
let gl: typeof import('gl') | undefined;
try {
  gl = require('gl') as typeof import('gl');
  if (!gl(1, 1)) gl = undefined;
} catch {
  gl = undefined;
}

imageCases('native GL', 'webgl', gl ? { gl } : undefined, ['medium']);

afterAll(() => {
  // the timings, differences and peak by `STRUCT_IMAGE_REPORT=1` (a passing file's console is not shown)
  if (timings.length && process.env.STRUCT_IMAGE_REPORT)
    process.stderr.write(`image path (native GL) ${JSON.stringify({ timings, seams, peaks })}\n`);
});
