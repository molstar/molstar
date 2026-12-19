/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// MolScript, the built-in query language (plugin › Targets › Resolution), and what every language's compile shares:
// text compiled when read, never run, an error with where it is (EC-5). Imports no transpiler.

import type { Expression } from '@molstar/struct-query-language/language/expression';
import { parseMolScript } from '@molstar/struct-query-language/language/parser';
import { SymbolMap as MolQLSymbols } from '@molstar/struct-query-language/language/symbol-table';
import { expressionValidationIssues } from '@molstar/struct-query-language/language/validation';
import {
  SymbolMap as MolScriptSymbols,
  transpileMolScript,
} from '@molstar/struct-query-language/script/mol-script/symbols';
import type { QueryLanguageEntry, ScriptExpression } from './types.js';

/** The parsers' `line L column C` as an offset into `text`. */
export function errorOffset(text: string, message: string): number | undefined {
  const m = /line (\d+) column (\d+)/.exec(message);
  if (!m) return undefined;
  const lines = text.split('\n');
  let offset = 0;
  for (let i = 0; i < +m[1] - 1 && i < lines.length; i++) offset += lines[i].length + 1;
  return Math.min(text.length, offset + +m[2] - 1);
}

/** A compile's result: the expression checked, or the error with its offset where the parser gives one. */
export function compiled(
  text: string,
  compile: () => Expression,
): { expression: ScriptExpression } | { error: string; offset?: number } {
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
