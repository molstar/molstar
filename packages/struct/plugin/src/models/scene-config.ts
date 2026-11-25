/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { CurrentRule } from './scene-types.js';

/**
 * The scene's configuration items (plugin › Scene, Configuration): `config.scene.*`, `config.component.*` and
 * `config.properties.*` in the plugin's configuration.
 */
export interface SceneConfig {
  readonly scene: {
    /** F-STRUCT-8's order: a named structure, else the focused one, else the selection's, else every visible one. */
    readonly current: { readonly rule: readonly CurrentRule[] };
    /** Facts computed when first read (true) or for every structure as it is made. */
    readonly facts: { readonly lazy: boolean };
    /** Hiding is an edit of the picture (an undo step, coalesced per gesture); false: visibility as view state. */
    readonly visibilityUndoable: boolean;
    readonly switch: {
      /** What an assembly or model switch does with the focus. */
      readonly focus: 'clear' | 'reresolve';
      /** A component that resolves to nothing after a switch is kept (says "empty") or removed. */
      readonly emptyComponents: 'keep' | 'remove';
    };
  };
  readonly component: {
    /** Past this many ranges a component made from the selection keeps its atoms (a bundle). */
    readonly fromSelection: { readonly maxRanges: number };
    /** Re-resolve components on each trajectory frame. */
    readonly reresolveOnFrame: boolean;
  };
  readonly properties: {
    /** Property ids attached to each structure as it is made. */
    readonly autoAttach: readonly string[];
  };
  readonly camera: {
    /** The camera history `camera.back` steps through. */
    readonly historySize: number;
    /** A camera move's default duration (ms). */
    readonly durationMs: number;
  };
}

export function DefaultSceneConfig(): SceneConfig {
  return {
    scene: {
      current: { rule: ['named', 'focused', 'selection', 'visible'] },
      facts: { lazy: true },
      visibilityUndoable: true,
      switch: { focus: 'clear', emptyComponents: 'keep' },
    },
    component: { fromSelection: { maxRanges: 1000 }, reresolveOnFrame: false },
    properties: { autoAttach: [] },
    camera: { historySize: 20, durationMs: 250 },
  };
}
