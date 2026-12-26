/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Struct*'s named glyphs (plugin › Commands, Icons): the molecular concepts no generic icon set covers, registered with
// `@molstar/ui`'s `Icon` (`registerIcons`) where the plugin's commands carry them. Drawn on the same 24x24 grid and in
// the same stroke style as Lucide (2px round strokes, no fill but Stop's; `Icon` sets the stroke attributes on the root), so they
// sit next to Lucide icons. Drawn to Lucide's optical size (ui's styles §4.1): a compact shape about 18 of 24 units,
// a round or wide one up to 20-22, and about the ink of a Lucide icon, so a row of them reads even at 12-20 px. Nothing
// finer than reads at 12 px: no hollow circle under r 1.75, a unit clear between parallel strokes. A tiny square of
// stroke 2 (3 units) reads as a solid block. A glyph of an extension (an `IconGlyph`: this markup, as a string starting
// with `<`) follows the same rules and lives in the extension's stub (a few hundred bytes), not here: this file is for
// what the plugin and its viewer show.

import { type IconGlyph, registerIcons } from '@molstar/ui/icons';

export const StructIcons = {
  /** Mol*'s mark (the viewer's Home): the outline of its eight-armed star, sharp corners as in the logo. */
  molstar:
    '<path stroke-linejoin="miter" d="M10.07 3.1h3.86v4.24l3-3 2.73 2.73-3 3h4.24v3.86h-4.24l3 3-2.73 2.73-3-3v4.24h-3.86v-4.24l-3 3-2.73-2.73 3-3H3.1v-3.86h4.24l-3-3 2.73-2.73 3 3z"/>',
  /** Three balls of one size joined by two bonds. */
  'ball-and-stick':
    '<circle cx="12" cy="6.5" r="3"/><circle cx="6" cy="17" r="3"/><circle cx="18" cy="17" r="3"/><path d="m10.5 9.1-3 5.3M13.5 9.1l3 5.3"/>',
  /** A helix side on: the passes in front as long strokes, the passes behind short and stopped before the turns. */
  cartoon:
    '<path d="M3.38 16.5 4.62 7.5M5.5 5C8.5 5 8.5 19 11.5 19M12.38 16.5 13.62 7.5M14.5 5C17.5 5 17.5 19 20.5 19"/>',
  /** A hexagonal ring with a substituent. */
  ligand:
    '<path d="M8.5 5.5l6.06 3.5v7L8.5 19.5 2.44 16V9z"/><path d="m14.56 9 2.17-1.25"/><circle cx="18.46" cy="6.75" r="2"/>',
  /** Snapshots: a frame holding a molecule (a ring), another frame behind it. */
  snapshots:
    '<rect x="7" y="3" width="14" height="14" rx="2"/><path d="M3 7v12a2 2 0 0 0 2 2h12"/><path d="M14 6.5l3.03 1.75v3.5L14 13.5l-3.03-1.75v-3.5z"/>',
  /** Two distance arrows with end bars. */
  'measure-distance': '<path d="M3 6v12M21 6v12M3 12h18M7 9l-4 3 4 3M17 9l4 3-4 3"/>',
  /** Two rays from a vertex with an arc between them. */
  'measure-angle': '<path d="M3 20h18M3 20 17 5M12 20a9 9 0 0 0-2.86-6.58"/>',
  /** A row of residue blocks with a position ruler above. */
  sequence:
    '<rect x="3" y="10" width="3.5" height="7" rx="1"/><rect x="10.25" y="10" width="3.5" height="7" rx="1"/><rect x="17.5" y="10" width="3.5" height="7" rx="1"/><path d="M4.75 5v2M12 5v2M19.25 5v2"/>',
  /** A kinemage: two atoms and the contact dots between them, as Probe writes them (the Kinemage tab). */
  kinemage:
    '<circle cx="6.5" cy="15.5" r="4"/><circle cx="17.5" cy="8.5" r="4"/><path d="M10 9h.01M12.5 11.5h.01M15 14h.01M9 12h.01M14.5 17h.01M11.5 15h.01"/>',
  /** An assembly: three subunits, touching (the Structure tab). */
  structure:
    '<circle cx="12" cy="8.25" r="4"/><circle cx="7.75" cy="15.75" r="4"/><circle cx="16.25" cy="15.75" r="4"/>',
  /** Two spheres, the front one hiding part of the one behind. */
  spacefill: '<circle cx="14" cy="14" r="6.5"/><path d="M7.53 13.4A5 5 0 1 1 13.4 7.53"/>',
  /** A blob outline with a fold. */
  surface:
    '<path d="M12 3c3 0 4 2 7 3s3 4 2 7-1 5-4 6-5 3-8 2-6-3-6-6 0-5 2-7 4-5 7-5z"/><path d="M9 11.5c1.5-2 4-2 6 0"/>',
  /** The same smoothed: a rounder outline, the level under it inside. */
  'gaussian-surface':
    '<path d="M9.5 4.5c3-.8 5 .9 7 1.9s4.5 2.6 4.5 6-3 7.1-8 7.1-10-2.5-10-7.5 3.5-6.7 6.5-7.5z"/><path d="M10 9.5c1.8-.4 2.8.3 4 .9s2 1.3 2 2.6-1.3 2.5-3.5 2.5S8 14.5 8 12.5s.8-2.7 2-3z"/>',
  /** Stop, as it is drawn everywhere: a filled square (a dot in a ring reads as "record"). */
  stop: '<rect x="6" y="6" width="12" height="12" rx="1.5" fill="currentColor"/>',
  /** Two offset outlines. */
  superpose:
    '<path d="M9.5 3.5l5.63 3.25v6.5L9.5 16.5l-5.63-3.25v-6.5z"/><path d="M14.5 7.5l5.63 3.25v6.5L14.5 20.5l-5.63-3.25v-6.5z"/>',
  /** Stacked frames. */
  trajectory:
    '<rect x="3" y="11" width="10" height="10" rx="2"/><path d="M7 7h8a2 2 0 0 1 2 2v8"/><path d="M11 3h8a2 2 0 0 1 2 2v8"/>',
  /** A box with an atom crossing its face: a simulation's periodic box. */
  'periodic-box': '<path d="M4 8h12v12H4z"/><path d="M4 8l4-4h12v12l-4 4M16 8l4-4"/><circle cx="16" cy="14" r="2"/>',
  /** A wireframe cube around a density contour. */
  volume:
    '<path d="M12 2.5l8.5 4.75v9.5L12 21.5l-8.5-4.75v-9.5z"/><path d="M8.5 12.5c0-2.5 2-4 3.5-4s3.5 1.5 3.5 4-1.5 3-3.5 3-3.5-.5-3.5-3z"/>',
  /** A cube cut by a plane through its middle: a slice of a volume. */
  'volume-slice': '<path d="M12 3l8.5 4.5v9L12 21l-8.5-4.5v-9z"/><path d="M3.5 12 12 7.5l8.5 4.5-8.5 4.5z"/>',
  // Picking levels (granularity), after stories-untold's pick-level glyphs: one mark per level, simple at 15 px.
  /** One atom. */
  'pick-atom': '<circle cx="12" cy="12" r="6"/>',
  /** A residue: one ring. */
  'pick-residue': '<path d="M12 3.5l7.36 4.25v8.5L12 20.5l-7.36-4.25v-8.5z"/>',
  /** A chain: beads on a string. */
  'pick-chain':
    '<circle cx="5" cy="15" r="2.5"/><circle cx="12" cy="9" r="2.5"/><circle cx="19" cy="15" r="2.5"/><path d="m7 13.3 3-2.6M14 10.7l3 2.6"/>',
  /** An entity: the same chain, many copies. */
  'pick-entity':
    '<circle cx="5" cy="8" r="1.75"/><circle cx="12" cy="8" r="1.75"/><circle cx="19" cy="8" r="1.75"/><circle cx="5" cy="16" r="1.75"/><circle cx="12" cy="16" r="1.75"/><circle cx="19" cy="16" r="1.75"/>',
  /** A whole model: a filled-looking outline. */
  'pick-model': '<rect x="4" y="4" width="16" height="16" rx="4"/><circle cx="12" cy="12" r="3"/>',
  // The level in every instance: its mark, smaller at the lower left, and a copy's corner behind it at the upper right.
  /** One atom, in every instance. */
  'pick-atom-instances': '<circle cx="10" cy="14" r="5"/><path d="M8 4h9a2 2 0 0 1 2 2v9"/>',
  /** A residue, in every instance. */
  'pick-residue-instances':
    '<path d="M10 8.5l4.76 2.75v5.5L10 19.5l-4.76-2.75v-5.5z"/><path d="M8 4h9a2 2 0 0 1 2 2v9"/>',
  /** A chain, in every instance. */
  'pick-chain-instances':
    '<circle cx="4.5" cy="17" r="2"/><circle cx="10" cy="12" r="2"/><circle cx="15.5" cy="17" r="2"/><path d="m6 15.6 2.5-2.2M11.5 13.4l2.5 2.2M8 4h9a2 2 0 0 1 2 2v9"/>',
} as const satisfies Record<string, IconGlyph>;

/** Struct*'s glyph names, as `Icon` takes them once registered. */
export type StructIconName = keyof typeof StructIcons;

declare module '@molstar/ui/icons' {
  interface AppIconNames extends Record<StructIconName, true> {}
}

/**
 * Registers Struct*'s glyphs with `Icon` (plugin › Commands, Icons): the plugin before its commands are made, the
 * viewer at its start, the Struct* stories' preview (a mock draws without a plugin; a test's plugin registers them
 * itself). Again is a no-op (the same glyphs under the same names).
 */
export function registerStructIcons(): void {
  registerIcons(StructIcons);
}
