/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's commands' params (the package's `_spec`, Plugin part): the loaded part's only.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

/** The commands' params (the loaded commands': the stub declares none, so the app's start carries none). */
export const AssemblySymmetryParams = {
  fetch: () => ({
    structure: PD.Text(''),
    ifCovered: PD.Boolean(false, { description: 'A structure the service does not cover answers none' }),
  }),
  show: () => ({
    structure: PD.Text(''),
    symmetry: PD.Numeric(0, { min: 0, step: 1 }, { description: 'A symmetry by its number (1, 2, …); 0: the chosen' }),
    visible: PD.Boolean(true),
  }),
  hide: () => ({ structure: PD.Text('') }),
  set: () => ({
    structure: PD.Text(''),
    symmetry: PD.Numeric(0, { min: 0, step: 1 }, { description: 'A symmetry by its number (1, 2, …); 0: unchanged' }),
    colorByCluster: PD.Boolean(false),
  }),
  setAxes: () => ({ ref: PD.Text(''), path: PD.Text(''), value: PD.Value<unknown>(undefined) }),
} as const;
