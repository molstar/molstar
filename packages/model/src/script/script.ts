/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Script as ScriptLanguage } from '@molstar/struct-query-language/script';
import type { Expression } from '@molstar/struct-query-language/language/expression';
import {
  type StructureElement,
  QueryContext,
  StructureSelection,
  type Structure,
  type QueryFn,
  type QueryContextOptions,
} from '@molstar/model/model/structure';
import { compile } from './runtime/query/compiler.js';
import { MolScriptBuilder } from '@molstar/struct-query-language/language/builder';
import type { Script } from '@molstar/core/util/script';

export { ScriptImpl as Script };

type ScriptImpl = Script;

function ScriptImpl(expression: string, language: Script['language']): Script {
  return { expression, language };
}

namespace ScriptImpl {
  export const Info: { [k in Script['language']]: string } = {
    'mol-script': 'Mol-Script',
    pymol: 'PyMOL',
    vmd: 'VMD',
    jmol: 'Jmol',
  };
  export type Language = Script['language'];

  export function is(x: any): x is Script {
    return !!x && typeof (x as Script).expression === 'string' && !!(x as Script).language;
  }

  export function areEqual(a: Script, b: Script) {
    return a.language === b.language && a.expression === b.expression;
  }

  /** `mol-script` plus the languages enabled by importing a `transpilers/<lang>` module */
  export function getAvailableLanguages(): Language[] {
    return ScriptLanguage.getAvailableLanguages();
  }

  export function toExpression(script: Script): Expression {
    return ScriptLanguage.toExpression(script);
  }

  export function toQuery(script: Script): QueryFn<StructureSelection> {
    const expression = toExpression(script);
    return compile<StructureSelection>(expression);
  }

  export function toLoci(script: Script, structure: Structure): StructureElement.Loci {
    const query = toQuery(script);
    const result = query(new QueryContext(structure));
    return StructureSelection.toLociWithSourceUnits(result);
  }

  export function getStructureSelection(
    expr: Expression | ((builder: typeof MolScriptBuilder) => Expression),
    structure: Structure,
    options?: QueryContextOptions,
  ) {
    const e = typeof expr === 'function' ? expr(MolScriptBuilder) : expr;
    const query = compile<StructureSelection>(e);
    return query(new QueryContext(structure, options));
  }
}
