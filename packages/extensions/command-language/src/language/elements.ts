/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MolScriptBuilder as B } from '@molstar/struct-query-language/language/builder';
import type { CommandBody, RepType, Sel } from './ir.js';
import { mapped } from './selection.js';

// Colors by element, as PyMOL's and ChimeraX's commands give them: a color an element, on what has any of it.

/** The atoms of an element within a selection: each part intersected with `elem X`. */
export function ofElement(s: Sel, element: string): Sel {
  const test = B.struct.generator.atomGroups({
    'atom-test': B.core.rel.eq([B.acp('elementSymbol'), B.es(element)]),
  });
  return mapped(s, `(${s.text}) and elem ${element}`, (molql) => B.struct.modifier.intersectBy({ 0: molql, by: test }));
}

/** A color command for each element of a table. */
export function colorElements(
  s: Sel,
  colors: Readonly<Record<string, number>>,
  reps?: readonly RepType[],
): CommandBody[] {
  return Object.entries(colors).map(([e, rgb]) => ({
    kind: 'color',
    sel: ofElement(s, e),
    color: { rgb },
    optional: true,
    ...(reps ? { reps } : {}),
  }));
}
