/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

/**
 * What a line's or a point's size is in (`Lines.Params.lineSizeUnit`, `Points.Params.pointSizeUnit`): CSS pixels, or Å
 * in the scene (projected as a sphere's radius is)
 */
export type SizeUnit = 'pixel' | 'angstrom';
export const SizeUnitOptions: readonly (readonly [SizeUnit, string])[] = [
  ['pixel', 'Pixels'],
  ['angstrom', 'Å'],
];

/** The size unit param of `what` (`SizeUnit`), `defaultValue` by default */
export function SizeUnitParam(what: 'line' | 'point', defaultValue: SizeUnit = 'pixel') {
  return PD.Select<SizeUnit>(defaultValue, SizeUnitOptions, {
    label: 'Size Unit',
    description: `What the ${what}'s size is in: CSS pixels (as large at any distance; an image draws them at its share of the canvas) or Å (in the scene, smaller farther away).`,
  });
}
