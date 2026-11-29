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
      /** What a lasso picks (when built). */
      readonly lasso: Granularity;
    };
    /** A press that moved this far before release was a rotate or a pan, never a click (px). */
    readonly clickSlopPx: { readonly pointer: number; readonly touch: number };
    readonly labels: {
      /** Lines a label shows; the rest are "+ N more" (the view's cut). */
      readonly maxLines: number;
      /** The formats shown as written; a line in another is shown as its text. */
      readonly formats: readonly LabelFormat[];
      /** When a view reads the lines after the pointer rests: the core's, the extensions'. */
      readonly delayMs: { readonly core: number; readonly extensions: number };
      /** A provider past it is skipped for that hover; three in a row, off for the session. */
      readonly budgetMs: number;
      /** Priorities by provider id over each provider's own (higher first). */
      readonly priority: Readonly<Record<string, number>>;
    };
    /** Per channel: its color on 2D surfaces (unset: the theme's), its priority for the one 3D highlight. */
    readonly channels: Readonly<Record<string, { readonly color?: string; readonly priority: number }>>;
    readonly marks: {
      /**
       * A mark's two tones; marks share the `marks` channel's priority. `primary` is drawn in 3D as the highlight (the
       * canvas look's highlight color; unset: that color on 2D surfaces too), `secondary` in the highlight's second
       * tone (the renderer's `highlightSecondaryColor`, the engine's marker bit 4). One source: a 2D surface reads them
       * here (plugin › Interaction › Channels).
       */
      readonly tones: { readonly primary?: string; readonly secondary?: string };
    };
    readonly touch: {
      /** A press held this long shows the hover label (ms). */
      readonly holdMs: number;
      readonly hover: 'hold' | 'off';
    };
    readonly plot: {
      /** A click on a plot's cell: selects the pair, or only marks. */
      readonly click: 'select' | 'mark';
    };
  };
  readonly events: {
    /** `immediate`: each click runs at once, then the double click's; `wait`: a click waits for a second. */
    readonly doubleClick: 'immediate' | 'wait';
    /** Two clicks on one target this close are a double click (ms). */
    readonly doubleClickMs: number;
  };
}

export function InteractionConfigDefaults(): InteractionConfig {
  return {
    interaction: {
      granularity: { hover: 'residue', focus: 'residue', measure: 'element', lasso: 'residue' },
      clickSlopPx: { pointer: 4, touch: 10 },
      labels: {
        maxLines: 6,
        formats: ['text', 'html', 'markdown'],
        delayMs: { core: 0, extensions: 120 },
        budgetMs: 2,
        priority: {},
      },
      channels: {
        hover: { priority: 50 },
        link: { priority: 45 },
        preview: { priority: 40 },
        measurement: { priority: 35 },
        search: { priority: 30 },
        marks: { priority: 10 },
      },
      marks: { tones: { secondary: '#e8730c' } },
      touch: { holdMs: 400, hover: 'hold' },
      plot: { click: 'select' },
    },
    events: { doubleClick: 'immediate', doubleClickMs: 300 },
  };
}
