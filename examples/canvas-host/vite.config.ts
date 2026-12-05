/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { defaultClientConditions, defineConfig } from 'vite';

// Workspace packages resolve to their sources through the `molstar-src` export condition, so no package needs to be
// built first. Two pages: the labels (sync) and the plane (composition).
export default defineConfig({
  resolve: { conditions: ['molstar-src', ...defaultClientConditions] },
  build: {
    outDir: 'build',
    emptyOutDir: true,
    target: 'es2022',
    sourcemap: false,
    rolldownOptions: { input: { labels: 'index.html', composition: 'composition.html' } },
  },
});
