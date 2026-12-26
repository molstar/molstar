/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The interaction's and the events' configuration items (plugin › Configuration): `config.interaction.*` beside the
// selection's part of it (`clickMode`, `granularity.select`, merged by `DefaultStructPluginConfig`) and `config.events.*`.

import type { Granularity } from '../selection/types.js';

export type LabelFormat = 'text' | 'html' | 'markdown';

export interface InteractionConfig {
  readonly interaction: {
    readonly granularity: {
      /**
       * What a hover lights and labels (and the context menu's pick takes) without a Selection feature; with one, the
       * picking level is the selection's, one for the hover, the clicks and the menu (v5's; plugin › Interaction ›
       * Granularity).
       */
      readonly hover: Granularity;
      /** What a double click focuses. */
      readonly focus: Granularity;
      /** What a click with the measure tool picks. */
      readonly measure: Granularity;
    };
    /** A press that moved this far before release was a rotate or a pan, never a click (px). */
    readonly clickSlopPx: { readonly pointer: number; readonly touch: number };
    readonly labels: {
      /** The formats shown as written; a line in another is shown as its text. */
      readonly formats: readonly LabelFormat[];
      /** When a view reads the lines after the pointer rests: the core's, the extensions'. */
      readonly delayMs: { readonly core: number; readonly extensions: number };
      /** An extension's provider past it three hovers in a row is off for the session. */
      readonly budgetMs: number;
      /** Priorities by provider id over each provider's own (higher first). */
      readonly priority: Readonly<Record<string, number>>;
    };
    /** Per channel: its priority for the one 3D highlight (marks aside). */
    readonly channels: Readonly<Record<string, { readonly priority: number }>>;
  };
  readonly events: {
    /** `immediate`: each click runs at once, then the double click's; `wait`: a click waits for a second. */
    readonly doubleClick: 'immediate' | 'wait';
    /** Two clicks on one target, or at one place of the canvas, this close are a double click (ms; the system's 500). */
    readonly doubleClickMs: number;
  };
}

export function InteractionConfigDefaults(): InteractionConfig {
  return {
    interaction: {
      granularity: { hover: 'residue', focus: 'residue', measure: 'element' },
      clickSlopPx: { pointer: 4, touch: 10 },
      labels: {
        formats: ['text', 'html', 'markdown'],
        delayMs: { core: 0, extensions: 120 },
        budgetMs: 2,
        priority: {},
      },
      channels: {
        // what an open menu is about stays lit while the pointer is on its rows (viewer › Selection › Menus)
        menu: { priority: 60 },
        hover: { priority: 50 },
        link: { priority: 45 },
        preview: { priority: 40 },
        measurement: { priority: 35 },
        search: { priority: 30 },
      },
    },
    events: { doubleClick: 'immediate', doubleClickMs: 500 },
  };
}
