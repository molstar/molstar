/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `QueryLanguages` feature (plugin › Targets › Resolution): PyMOL, VMD, Jmol and ChimeraX, the default composition's. Their
// transpilers (`transpilers.ts`) are imported by this module only, so a composition without the feature carries none of
// them. In the start, not fetched at the first query: reading a target is synchronous (a command's `check` reads it
// before the run).

import type { TranspileOptions } from '@molstar/struct-query-language/transpilers/transpiler';
import type { StructFeature } from '../spec.js';
import { compiled } from './molscript.js';
import { OwnWords, Transpilers } from './transpilers.js';
import type { QueryCompileOptions, QueryLanguageEntry } from './types.js';

export { errorOffset, MolScriptLanguage } from './molscript.js';

function transpiled(id: string, title: string): QueryLanguageEntry {
  return {
    id,
    title,
    compile: (text, options?: QueryCompileOptions) => {
      return compiled(text, () => Transpilers[id](text, options as TranspileOptions | undefined));
    },
    words: OwnWords[id],
  };
}

export const PyMolLanguage = transpiled('pymol', 'PyMOL');
export const VmdLanguage = transpiled('vmd', 'VMD');
export const JmolLanguage = transpiled('jmol', 'Jmol');
export const ChimeraXLanguage: QueryLanguageEntry = {
  ...transpiled('chimerax', 'ChimeraX'),
  perStructure: (text) =>
    /(^|[^#])#(?!#)/.test(text) ? 'numbers' : /(^|[^\w@:/-])sel(?![\w>=<!])/i.test(text) ? 'selection' : undefined,
};

/** PyMOL, VMD, Jmol and ChimeraX: the default composition's languages (a minimal plugin reads MolScript only). */
export const QueryLanguages: StructFeature = {
  id: 'query-languages',
  title: 'Query languages',
  targets: { languages: [PyMolLanguage, VmdLanguage, JmolLanguage, ChimeraXLanguage] },
};
