/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// story-previews.ts
declare module 'virtual:story-package-previews' {
  import type { Decorator } from '@storybook/web-components-vite';

  const decorators: Decorator[];
  export default decorators;
}

// packed-app.ts
declare module 'virtual:packed-app/double-helix' {
  const packed: import('./packed-app.js').PackedHelix;
  export default packed;
}
declare module 'virtual:packed-app/gramicidin-tour' {
  const packed: import('./packed-app.js').PackedTour;
  export default packed;
}
declare module 'virtual:packed-app/*' {
  const packed: import('./packed-app.js').PackedApp;
  export default packed;
}

// what makes the examples' pages
declare module '@molstar/double-helix-example/scripts/ways.mjs' {
  export function makeWays(): Promise<Record<import('./packed-app.js').HelixWay, string>>;
}
declare module '@molstar/gramicidin-tour-example/scripts/app.mjs' {
  type From = { readonly molstar?: string };
  export function makeApp(from?: From): Promise<{
    readonly viewer: string;
    readonly exported: string;
    readonly app: string;
    readonly file: { readonly name: string; readonly bytes: Uint8Array };
    readonly items: readonly { readonly name: string; readonly size: number }[];
  }>;
  export function writeRuntime(folder: string, from?: From): Promise<void>;
}
