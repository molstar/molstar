/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `test:browser`, the browser tier of `@molstar/ui`: the `*.browser.ts` cases under any `_test/` of `src/`, each
// building its fixture page with Vite into a folder of its own and loading it from `file://` in Playwright's installed
// Chromium (never downloaded). Opt in, by hand; never in CI, in no lane of the root `vitest.config.ts`.
import { join } from 'node:path';
import { defineConfig } from 'vitest/config';

const root = join(import.meta.dirname, 'src');
export default defineConfig({
  root,
  test: {
    include: ['**/_test/**/*.browser.ts'],
    environment: 'node',
    testTimeout: 180_000,
    hookTimeout: 180_000,
    fileParallelism: false,
  },
});
