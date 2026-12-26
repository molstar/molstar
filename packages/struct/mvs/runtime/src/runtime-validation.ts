/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Expression } from '@molstar/struct-query-language/language/expression';
import { compile } from '@molstar/model/script/runtime/query/base';
import { type QueryWork, TooMuchWork } from '@molstar/model/model/structure';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/base';
import { SymbolMap } from '@molstar/struct-query-language/language/symbol-table';
import {
  molQLValidationIssues as syntaxValidationIssues,
  visitMolQLExpressions,
} from '@molstar/mvs-builder/molql-validation';
import { MVSTreeSchema } from '@molstar/mvs-builder/tree/mvs/mvs-tree';
import { MVSAnimationSchema } from '@molstar/mvs-builder/tree/animation/animation-tree';
import type { Tree } from '@molstar/mvs-builder/tree/generic/tree-schema';
import type { PluginContext } from '@molstar/engine/context';

/** Preserve runtime MolScript compiler validation after the builder becomes standalone. */
export function molQLValidationIssues(tree: Tree, work?: QueryWork): string[] | undefined {
  const schema = tree.kind === 'animation' ? MVSAnimationSchema : MVSTreeSchema;
  const syntaxIssues = syntaxValidationIssues(tree, {
    schema,
    getSymbol: (name) => DefaultQueryRuntimeTable.getRuntime(name)?.symbol ?? SymbolMap[name],
  });
  if (syntaxIssues) return syntaxIssues.map((issue) => `Invalid MolQL expression: ${issue}`);
  const issues: string[] = [];
  const validationCache = new WeakMap<object, true | string>();
  visitMolQLExpressions(
    tree,
    (expression, path) => {
      if (!Expression.is(expression) || !Expression.isApply(expression)) {
        issues.push(`${path}: MolQL expression must be a MolScript application`);
      } else {
        const cacheKey = expression !== null && typeof expression === 'object' ? expression : undefined;
        let result = cacheKey ? validationCache.get(cacheKey) : undefined;
        if (result === undefined) {
          try {
            compile(expression, work);
            result = true;
          } catch (e) {
            // (too much: its part says so where it is made, and may be tried again; the rest is there)
            if (e instanceof TooMuchWork) return;
            result = `Invalid MolQL expression: ${e instanceof Error ? e.message : String(e)}`;
          }
          if (cacheKey) validationCache.set(cacheKey, result);
        }
        if (result !== true) issues.push(`${path}: ${result}`);
      }
    },
    { schema },
  );
  return issues.length ? issues : undefined;
}

export function validateMolQLTree(tree: Tree, label: string, plugin: PluginContext, work?: QueryWork): void {
  const issues = molQLValidationIssues(tree, work);
  if (!issues) return;
  console.warn(`Invalid ${label} tree:\n${issues.join('\n')}`);
  console.error(`${label} tree validation issues:`);
  plugin.log.error(`${label} tree validation issues:`);
  for (const line of issues) {
    console.error(' ', line);
    plugin.log.error(line);
  }
  throw new Error('FormatError');
}
