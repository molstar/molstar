/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Query languages (plugin › Targets › Resolution): MolScript is built in; PyMOL, VMD and Jmol come from
// `@molstar/query-language`'s transpilers as a feature (`QueryLanguages`, the default composition's), so a minimal
// plugin carries none. Text is compiled when read, never run: an error says where (EC-5).

import { parseMolScript } from '@molstar/query-language/language/parser';
import { SymbolMap as MolQLSymbols } from '@molstar/query-language/language/symbol-table';
import { expressionValidationIssues } from '@molstar/query-language/language/validation';
import type { Expression } from '@molstar/query-language/language/expression';
import { SymbolMap as MolScriptSymbols, transpileMolScript } from '@molstar/query-language/script/mol-script/symbols';
import { transpiler as jmol } from '@molstar/query-language/transpilers/jmol/parser';
import { transpiler as pymol } from '@molstar/query-language/transpilers/pymol/parser';
import type { TranspileOptions } from '@molstar/query-language/transpilers/transpiler';
import { transpiler as vmd } from '@molstar/query-language/transpilers/vmd/parser';
import type { StructFeature } from '../spec.js';
import type { QueryCompileOptions, QueryLanguageEntry, ScriptExpression } from './types.js';

/** The parsers' `line L column C` as an offset into `text`. */
export function errorOffset(text: string, message: string): number | undefined {
  const m = /line (\d+) column (\d+)/.exec(message);
  if (!m) return undefined;
  const lines = text.split('\n');
  let offset = 0;
  for (let i = 0; i < +m[1] - 1 && i < lines.length; i++) offset += lines[i].length + 1;
  return Math.min(text.length, offset + +m[2] - 1);
}

function compiled(text: string, compile: () => Expression) {
  try {
    const expression = compile();
    const issues = expressionValidationIssues(expression);
    if (issues) return { error: issues.join('; ') };
    return { expression: expression as ScriptExpression };
  } catch (e) {
    const error = e instanceof Error ? e.message : String(e);
    const offset = errorOffset(text, error);
    return offset === undefined ? { error } : { error, offset };
  }
}

/** MolScript: one expression, its symbols checked before it is expanded. */
export const MolScriptLanguage: QueryLanguageEntry = {
  id: 'molscript',
  title: 'MolScript',
  compile: (text) =>
    compiled(text, () => {
      const parsed = parseMolScript(text);
      if (parsed.length !== 1) throw new Error(parsed.length ? 'Expected one expression' : 'No query');
      const issues = expressionValidationIssues(parsed[0], {
        getSymbol: (name) => MolScriptSymbols[name]?.symbol ?? MolQLSymbols[name],
      });
      if (issues) throw new Error(issues.join('; '));
      return transpileMolScript(parsed[0]);
    }),
};

function transpiled(
  id: string,
  title: string,
  transpile: (text: string, options?: TranspileOptions) => Expression,
): QueryLanguageEntry {
  return {
    id,
    title,
    compile: (text, options?: QueryCompileOptions) =>
      compiled(text, () =>
        transpile(
          text,
          options?.resolveName ? { resolveName: options.resolveName as TranspileOptions['resolveName'] } : undefined,
        ),
      ),
  };
}

export const PyMolLanguage = transpiled('pymol', 'PyMOL', pymol);
export const VmdLanguage = transpiled('vmd', 'VMD', vmd);
export const JmolLanguage = transpiled('jmol', 'Jmol', jmol);

/** PyMOL, VMD and Jmol: the default composition's languages (a minimal plugin reads MolScript only). */
export const QueryLanguages: StructFeature = {
  id: 'query-languages',
  title: 'Query languages',
  targets: { languages: [PyMolLanguage, VmdLanguage, JmolLanguage] },
};
