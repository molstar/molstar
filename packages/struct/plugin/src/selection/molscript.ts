/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// MolScript, the built-in query language (plugin › Targets › Resolution), and what every language's compile shares:
// text compiled when read, never run, an error with where it is (EC-5). Imports no transpiler.

import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/base';
import { Expression } from '@molstar/struct-query-language/language/expression';
import { parseMolScript } from '@molstar/struct-query-language/language/parser';
import { SymbolMap as MolQLSymbols } from '@molstar/struct-query-language/language/symbol-table';
import { expressionValidationIssues } from '@molstar/struct-query-language/language/validation';
import {
  SymbolMap as MolScriptSymbols,
  transpileMolScript,
} from '@molstar/struct-query-language/script/mol-script/symbols';
import { UnknownWordError } from '@molstar/struct-query-language/transpilers/words';
import { plainText } from '../security/text.js';
import type { QueryLanguageEntry, ScriptExpression } from './types.js';

/** A MolQL symbol: its own, or one an extension's property adds (what the runtime evaluates). */
const molQLSymbol = (name: string) => MolQLSymbols[name] ?? DefaultQueryRuntimeTable.getRuntime(name)?.symbol;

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
):
  | { expression: ScriptExpression }
  | { error: string; offset?: number; unknown?: { word: string; compared: boolean } } {
  try {
    const expression = compile();
    const issues = expressionValidationIssues(expression, { getSymbol: molQLSymbol });
    if (issues) return { error: issues.join('; ') };
    return { expression: expression as ScriptExpression };
  } catch (e) {
    const error = e instanceof Error ? e.message : String(e);
    const offset = errorOffset(text, error);
    return {
      error,
      ...(offset === undefined ? {} : { offset }),
      ...(e instanceof UnknownWordError ? { unknown: { word: e.word, compared: e.compared } } : {}),
    };
  }
}

/** What an expression is instead of a selection, or none: a value alone runs into an engine error at the first atom. */
function notSelection(e: Expression): string | undefined {
  if (!Expression.isApply(e)) return 'a word or a value, not a selection';
  const type = Expression.isSymbol(e.head) ? MolQLSymbols[e.head.name]?.type : undefined;
  return type?.kind === 'value' || type?.kind === 'oneof' ? 'a value, not a selection' : undefined;
}

/**
 * Why an expression that code made selects nothing, before the engine runs into it: a symbol nothing has, an argument
 * misspelled, left out or of another type than declared, a value that is no selection, calls nested without end. Any
 * value can be given, and nothing else is to walk one before it. None: it can be tried.
 */
export function expressionProblem(expression: unknown): string | undefined {
  const [issue] =
    expressionValidationIssues(expression, {
      getSymbol: molQLSymbol,
      requiredArguments: true,
      argumentTypes: true,
    }) ?? [];
  // (what names its symbol needs no path to it)
  if (issue) return issue.replace(/^expression\S*: (?=.*symbol ')/i, '');
  const problem = notSelection(expression as Expression);
  return problem && `It is ${problem}`;
}

/** MolScript: one expression, its symbols checked before it is expanded, and that it selects. */
export const MolScriptLanguage: QueryLanguageEntry = {
  id: 'molscript',
  title: 'MolScript',
  compile: (text) =>
    compiled(text, () => {
      const parsed = parseMolScript(text);
      if (parsed.length !== 1) throw new Error(parsed.length ? 'Expected one expression' : 'No query');
      const issues = expressionValidationIssues(parsed[0], {
        getSymbol: (name) => MolScriptSymbols[name]?.symbol ?? molQLSymbol(name),
      });
      if (issues) throw new Error(issues.join('; '));
      const expression = transpileMolScript(parsed[0]);
      const problem = notSelection(expression);
      if (problem) throw new Error(`'${plainText(text.trim(), 80).text}' is ${problem}`);
      return expression;
    }),
};
