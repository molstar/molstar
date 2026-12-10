/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The beside rings' door (_spec/README.md "Render", Section layouts, Beside: lazy): their plan, placement, drawing and
// hit (`layout/rings-beside.ts`) load the first time a spec holds a section with `beside`, a model waiting for them
// (`withViewKind`), so a beside ring is never drawn stacked first. Why lazy: a view without one pays nothing for it.

import type { Node } from '@molstar/core/repr/tree';
import { withViewKind } from '@molstar/seq-core/resolve';

type Beside = typeof import('./layout/rings-beside.js');

export const BesideHooks: {
  plan?: Beside['besidePlan'];
  diameter?: Beside['besideDiameter'];
  config?: Beside['besideConfig'];
  top?: Beside['besideTop'];
  layout?: Beside['BesideRingsLayout'];
  gap?: number;
} = {};

/** Loads the beside rings' chunk. */
export function loadBeside(): Promise<void> {
  return import('./layout/rings-beside.js').then((m) => {
    BesideHooks.plan = m.besidePlan;
    BesideHooks.diameter = m.besideDiameter;
    BesideHooks.config = m.besideConfig;
    BesideHooks.top = m.besideTop;
    BesideHooks.layout = m.BesideRingsLayout;
    BesideHooks.gap = m.BesideGap;
  });
}

let registered = false;

/** Registers the chunk with resolve (the tracks layout calls it): loaded when a spec holds a section with `beside`. */
export function registerBeside(): void {
  if (registered) return;
  registered = true;
  withViewKind('section', loadBeside, (s: Node) => s.params?.beside !== undefined);
}
