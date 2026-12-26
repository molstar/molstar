/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { SeqViewerSpec } from '@molstar/seq-viewer/headless';

/**
 * A click on a residue is the plugin's to decide (told to the link's `pick`): one click model for the canvas, the band
 * and its lenses (plugin › Events › Bindings); drags and keys but Escape stay Seq*'s.
 */
export const BandSelect = { clicks: 'pick' } as const;

/**
 * A double click on a residue is the plugin's too (its second click a pick, `sequence.dblclick`): Seq*'s own (a jump to
 * it) unbound there, so one double click focuses once.
 */
export const BandBindings: NonNullable<SeqViewerSpec['bindings']> = {
  overrides: [
    (['cell', 'item', 'row', 'column', 'track'] as const).map((target) => ({
      gesture: 'double-click' as const,
      target,
      action: null,
    })),
  ],
};
