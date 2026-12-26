/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A track's `color` from its 3D theme's own numbers (plugin › Sequence › Tracks): Seq*'s theme forms over a layer's
// value or category, so a residue has one color in the band and on the structure. Data only: no Seq* code.

/** A Seq* theme form (a node as data). */
export interface TrackColor {
  readonly kind: 'field';
  readonly params: { readonly name: 'value' | 'category'; readonly palette: object };
}

const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;
const field = (name: 'value' | 'category', kind: string, params: object): TrackColor => ({
  kind: 'field',
  params: { name, palette: { kind, params } },
});

/** A color a bin of the value: `edges` (one more than the colors, ascending), a shared edge the bin's above it. */
export const binnedColor = (edges: readonly number[], colors: readonly number[]) =>
  field('value', 'binned', { edges, colors: colors.map(hex) });

/** Colors spread evenly over the values `from` to `to` (either way round), interpolated; past an end, the end's. */
export function continuousColor(colors: readonly number[], [from, to]: readonly [number, number]): TrackColor {
  const last = colors.length - 1;
  const stops = colors.map((c, i): [string, number] => [hex(c), from + ((to - from) * i) / last]);
  return field('value', 'continuous', { colors: from > to ? stops.reverse() : stops, stops: 'absolute' });
}

/** A color a category (`ranges`). */
export const categoryColor = (colors: Readonly<Record<string, number>>) =>
  field('category', 'categorical', {
    colors: Object.fromEntries(Object.entries(colors).map(([k, c]) => [k, hex(c)])),
  });
