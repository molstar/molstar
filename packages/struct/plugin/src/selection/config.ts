/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The targets', the selection's and the focus's configuration items (plugin › Configuration): `config.targets.*`,
// `config.selection.*`, `config.focus.*`, `config.measurement.*`.

import type { Granularity, QueryLanguage } from './types.js';

export interface SelectionConfig {
  readonly targets: {
    /** Addresses read author numbering unless they say `label:`. */
    readonly numbering: 'auth' | 'label';
    /** Query text without a language: PyMOL where composed, else MolScript. */
    readonly defaultLanguage: QueryLanguage;
    /** A target in several structures where one is meant: `ask` (invalid, naming them) or `all`. */
    readonly ambiguous: 'ask' | 'all';
    /** Resolved targets kept (by key and structure version). */
    readonly cache: { readonly size: number };
  };
  readonly selection: {
    /** Selections kept for Restore; 0 turns it off. */
    readonly historySize: number;
    /** The order of additions kept (measurements, superposition). */
    readonly additions: { readonly limit: number };
    /** Saving under a name in use: replace (undoable) or a suffixed name. */
    readonly saveNamed: { readonly onExisting: 'replace' | 'suffix' };
    /** Measure from the atoms added in order, or also a range's first and last atoms. */
    readonly measureFrom: 'additions' | 'additions-or-range';
    /** `selection.around`'s radius when none is given (Å). */
    readonly aroundRadius: number;
  };
  /** The interaction's items the selection reads (the interaction feature owns the rest of `config.interaction`). */
  readonly interaction: {
    /** The canvas's click mode at start: `interact`, a click focuses. */
    readonly clickMode: 'interact' | 'select';
    readonly granularity: {
      /** What a click selects when no level is given. */
      readonly select: Granularity;
    };
  };
  readonly focus: {
    /** Recent foci kept for "Focus again". */
    readonly history: { readonly limit: number };
    /** The surroundings' radius (Å). */
    readonly radius: number;
    /** Focusing frames the camera. */
    readonly frame: boolean;
  };
}

export function DefaultSelectionConfig(): SelectionConfig {
  return {
    targets: { numbering: 'auth', defaultLanguage: 'pymol', ambiguous: 'ask', cache: { size: 256 } },
    selection: {
      historySize: 10,
      additions: { limit: 64 },
      saveNamed: { onExisting: 'replace' },
      measureFrom: 'additions',
      aroundRadius: 5,
    },
    interaction: { clickMode: 'interact', granularity: { select: 'residue' } },
    focus: { history: { limit: 10 }, radius: 5, frame: true },
  };
}
