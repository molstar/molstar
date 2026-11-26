/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the code mocks' examples compile against that `@molstar/struct-plugin` does not export: the viewer
// (`@molstar/struct-viewer`, slice-2) and the few names the package lacks. The plugin's own API is the package's.

export * from './extensions.js';
export * from './loci.js';
export * from './viewer.js';
