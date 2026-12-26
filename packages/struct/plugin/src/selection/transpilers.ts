/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// PyMOL, VMD, Jmol and ChimeraX from `@molstar/struct-query-language`'s transpilers, imported only by the
// `QueryLanguages` feature (plugin › Targets › Resolution).

import type { Expression } from '@molstar/struct-query-language/language/expression';
import { OwnWords as chimeraxWords } from '@molstar/struct-query-language/transpilers/chimerax/keywords';
import { transpiler as chimerax } from '@molstar/struct-query-language/transpilers/chimerax/parser';
import { transpiler as jmol } from '@molstar/struct-query-language/transpilers/jmol/parser';
import { transpiler as pymol } from '@molstar/struct-query-language/transpilers/pymol/parser';
import { OwnWords as jmolWords } from '@molstar/struct-query-language/transpilers/jmol/explain';
import { OwnWords as pymolWords } from '@molstar/struct-query-language/transpilers/pymol/explain';
import { OwnWords as vmdWords } from '@molstar/struct-query-language/transpilers/vmd/explain';
import type { TranspileOptions } from '@molstar/struct-query-language/transpilers/transpiler';
import { transpiler as vmd } from '@molstar/struct-query-language/transpilers/vmd/parser';

export const Transpilers: Readonly<Record<string, (text: string, options?: TranspileOptions) => Expression>> = {
  pymol,
  vmd,
  jmol,
  chimerax,
};

/** What each has itself: no added word is one of these (plugin › Targets › Added words). */
export const OwnWords: Readonly<Record<string, ReadonlySet<string>>> = {
  pymol: pymolWords,
  vmd: vmdWords,
  jmol: jmolWords,
  chimerax: chimeraxWords,
};
