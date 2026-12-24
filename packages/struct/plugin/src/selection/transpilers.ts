/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// PyMOL, VMD and Jmol from `@molstar/struct-query-language`'s transpilers: a chunk of its own, imported only by the
// `QueryLanguages` feature (plugin › Targets › Resolution).

import type { Expression } from '@molstar/struct-query-language/language/expression';
import { transpiler as jmol } from '@molstar/struct-query-language/transpilers/jmol/parser';
import { transpiler as pymol } from '@molstar/struct-query-language/transpilers/pymol/parser';
import type { TranspileOptions } from '@molstar/struct-query-language/transpilers/transpiler';
import { transpiler as vmd } from '@molstar/struct-query-language/transpilers/vmd/parser';

export const Transpilers: Readonly<Record<string, (text: string, options?: TranspileOptions) => Expression>> = {
  pymol,
  vmd,
  jmol,
};
