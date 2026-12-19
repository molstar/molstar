/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `QueryLanguages` feature (plugin › Targets › Resolution): PyMOL, VMD and Jmol, the default composition's. Their
// transpilers are a chunk of their own (`transpilers.ts`), imported by this feature's `init` only, so a plugin without
// it never loads them. Loaded at creation, not at the first query: reading a target is synchronous (a command's
// `check` reads it before the run).

import type { TranspileOptions } from '@molstar/struct-query-language/transpilers/transpiler';
import type { StructFeature } from '../spec.js';
import { compiled } from './molscript.js';
import type { QueryCompileOptions, QueryLanguageEntry } from './types.js';

export { errorOffset, MolScriptLanguage } from './molscript.js';

let loaded: typeof import('./transpilers.js').Transpilers | undefined;
let loading: Promise<void> | undefined;

/** The transpilers' chunk, once. */
export function loadTranspilers(): Promise<void> {
  loading ??= import('./transpilers.js').then((m) => {
    loaded = m.Transpilers;
  });
  return loading;
}

function transpiled(id: string, title: string): QueryLanguageEntry {
  return {
    id,
    title,
    compile: (text, options?: QueryCompileOptions) => {
      const transpile = loaded?.[id];
      if (!transpile) return { error: `${title} is not loaded yet` };
      const o = options?.resolveName
        ? { resolveName: options.resolveName as TranspileOptions['resolveName'] }
        : undefined;
      return compiled(text, () => transpile(text, o));
    },
  };
}

export const PyMolLanguage = transpiled('pymol', 'PyMOL');
export const VmdLanguage = transpiled('vmd', 'VMD');
export const JmolLanguage = transpiled('jmol', 'Jmol');

/** PyMOL, VMD and Jmol: the default composition's languages (a minimal plugin reads MolScript only). */
export const QueryLanguages: StructFeature = {
  id: 'query-languages',
  title: 'Query languages',
  targets: { languages: [PyMolLanguage, VmdLanguage, JmolLanguage] },
  async init() {
    await loadTranspilers();
    return undefined;
  },
};
