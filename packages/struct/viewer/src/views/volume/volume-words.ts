/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The volume rows' words and keys (viewer › Volume › Rows), what Scene names before the rows' module loads: a
// Density row's picked key, a volume representation type's words and icon.

import { Color } from '@molstar/core/util/color';
import type { Ref } from '@molstar/struct-plugin';

/** The picked key of a structure's Density row (it has a node only while streaming is on). */
export const densityKey = (structure: Ref) => `density:${structure}`;
export const densityOf = (key: string | undefined): Ref | undefined =>
  key?.startsWith('density:') ? key.slice('density:'.length) : undefined;

/** The engine's volume representation types in people's words, and the commands' names for them. */
export const VolumeTypeWords: Readonly<Record<string, string>> = {
  isosurface: 'Isosurface',
  'direct-volume': 'Direct volume',
  slice: 'Slice',
  dot: 'Dots',
  segment: 'Segments',
};
export const VolumeTypeIcons: Readonly<Record<string, string>> = {
  isosurface: 'surface',
  'direct-volume': 'cloud',
  slice: 'volume-slice',
  dot: 'grip-vertical',
  segment: 'layers',
};

/** A color (`0xRRGGBB`) as CSS: the rows' marks, the inspectors' tiles and swatches. */
export const hexOf = (c: number) => Color.toHexStyle(Color(c & 0xffffff));

/** A density server by the service's name (its address is the tip): the two known ones, else its host. */
export function serviceWords(server: string | null | undefined): string {
  if (!server) return 'the server';
  let host = server;
  try {
    host = new URL(server).hostname;
  } catch {
    // not an absolute address: as given
  }
  if (host.endsWith('ebi.ac.uk')) return 'PDBe';
  return host.endsWith('rcsb.org') ? 'RCSB PDB' : host;
}
