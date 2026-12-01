/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// ANVIL's commands' params (the package's `_spec`, Plugin part): the loaded part's only.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { optional } from '@molstar/struct-plugin/models/scene-edit';
// the settings from `prop.ts`, never `algorithm.ts` first: the two import each other, the property's first
import { MembraneOrientationParams as ANVILParams } from '../prop.js';

const structure = () => PD.Text('');

/** The commands' params (the loaded commands': the stub declares none, so the app's start carries none). */
export const AnvilParams = {
  show: () => ({ structure: structure(), visible: optional(PD.Boolean(true)) }),
  structure: () => ({ structure: structure() }),
  look: () => ({
    structure: structure(),
    planes: optional(PD.Boolean(true, { description: 'Show the two planes' })),
    rims: optional(PD.Boolean(true, { description: 'Show the rims around them' })),
    dashed: optional(PD.Boolean(false, { label: 'Dashed rims' })),
    opacity: optional(PD.Numeric(0.5, { min: 0.01, max: 1, step: 0.01 }, { description: "The planes' opacity" })),
    color: optional(PD.Color(0xd3d3d3 as never)),
    radius: optional(
      PD.Numeric(1, { min: 0.01, max: 3, step: 0.01 }, { description: "The planes' radius as a factor" }),
    ),
  }),
  // v5's ANVIL settings, each optional (absent: its default)
  fit: () => ({
    structure: structure(),
    ...Object.fromEntries(Object.entries(ANVILParams).map(([k, p]) => [k, optional(p as PD.Any)])),
  }),
  set: () => ({ ref: PD.Text(''), path: PD.Text(''), value: PD.Value<unknown>(undefined) }),
} as const;
