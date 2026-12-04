/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin's quick allocation tier (plugin › Performance): the `*.quick.ts` cases under any `_test/` of `src/` (the
// hover path from the engine's hover event on; a still frame of a view, the camera mirror), bytes a step read exactly
// against `src/_test/perf-baseline.json` (`--update` writes it). The shared tier (`perfTests`, @molstar/test-harness/vitest). Opt in, by hand, never in CI:
// `pnpm -C packages/struct/plugin test:perf`.
import { join } from 'node:path';
import { defineConfig } from 'vitest/config';
import { perfTests } from '@molstar/test-harness/vitest';

const root = join(import.meta.dirname, 'src');
const base = perfTests(root);
export default defineConfig({ ...base, root, test: { ...base.test, include: ['**/_test/**/*.quick.ts'] } });
