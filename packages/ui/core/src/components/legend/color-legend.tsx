/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Legend as MolLegend } from '@molstar/core/util/legend';
import { colorToHex } from '../color/color-picker.js';
import { Legend, type LegendItem, type LegendRamp } from './legend.js';

/** A Mol* legend as the UI's `Legend`: a table's entries as swatches, a scale as a ramp with its ends. */
export function LegendView(props: { legend: MolLegend }) {
  const { legend } = props;
  if (legend.kind === 'table-legend') {
    const items: LegendItem[] = legend.table.map(([label, color]) => ({ label, color: colorToHex(color) }));
    return <Legend items={items} />;
  }
  return <Legend ramps={[legendRamp(legend.minLabel, legend.maxLabel, legend.colors)]} />;
}

/** A color list (plain colors spread evenly, or `[color, position]` pairs) as a ramp's stops. */
export function legendRamp(lo: string, hi: string, colors: readonly unknown[]): LegendRamp {
  const n = colors.length;
  return {
    lo,
    hi,
    stops: colors.map((c, i) =>
      Array.isArray(c)
        ? { t: c[1] as number, color: colorToHex(c[0] as number) }
        : { t: n === 1 ? 0 : i / (n - 1), color: colorToHex(c as number) },
    ),
  };
}
