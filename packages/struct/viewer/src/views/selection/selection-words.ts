/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel's words the start needs (the selection bar's atom menu): the common representation types and
// the Color swatches. Apart from the panel's model, which is its chunk's (viewer › Selection).

/** The common representation types (the type strip's, Scene's), each with its word. */
export const ShowTypes = [
  ['cartoon', 'Cartoon'],
  ['ball-and-stick', 'Ball & Stick'],
  ['spacefill', 'Spacefill'],
  ['molecular-surface', 'Molecular surface'],
  ['gaussian-surface', 'Gaussian surface'],
] as const;

/** The Color section's swatches: data colors (`0xRRGGBB`), the last a color the person sets. */
export const LayerColors: readonly (readonly [number, string])[] = [
  [0xe15759, 'Red'],
  [0xf28e2b, 'Orange'],
  [0xedc948, 'Yellow'],
  [0x59a14f, 'Green'],
  [0x4e79a7, 'Blue'],
  [0xb07aa1, 'Purple'],
  [0x9c755f, 'Brown'],
  [0xbab0ac, 'Grey'],
];
