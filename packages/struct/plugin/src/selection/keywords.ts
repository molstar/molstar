/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The keyword registry's built-in set (plugin › Targets › Resolution): each a name, a description and an expression,
// the engine's queries where it has them. A feature adds its own (`StructFeature.targets.keywords`). Read in any case
// and number (`Ligands`, `ions`).

import { MolScriptBuilder as MS } from '@molstar/query-language/language/builder';
import { all } from '@molstar/plugin/state/queries/structure/basic';
import { nonStandardPolymer } from '@molstar/plugin/state/queries/structure/residue';
import { backbone, sidechain } from '@molstar/plugin/state/queries/structure/structure';
import {
  branched,
  coarse,
  ion,
  ligand,
  lipid,
  nucleic,
  polymer,
  protein,
  water,
} from '@molstar/plugin/state/queries/structure/type';
import type { ScriptExpression, TargetKeyword } from './types.js';

const kw = (name: string, description: string, query: { readonly expression: unknown }): TargetKeyword => ({
  name,
  description,
  expression: query.expression as ScriptExpression,
});

export const BuiltInKeywords: readonly TargetKeyword[] = [
  kw('all', 'Everything', all),
  kw('polymer', 'Polymer chains', polymer),
  kw('protein', 'Protein chains', protein),
  kw('nucleic', 'Nucleic acid chains', nucleic),
  kw('ligand', 'Ligands', ligand),
  kw('water', 'Water', water),
  kw('ion', 'Ions', ion),
  kw('lipid', 'Lipids', lipid),
  kw('branched', 'Carbohydrates', branched),
  kw('coarse', 'Coarse elements', coarse),
  kw('non-standard', 'Non-standard residues in polymers', nonStandardPolymer),
  kw('backbone', 'The polymer backbone', backbone),
  kw('sidechain', 'Side chains', sidechain),
  {
    name: 'hydrogens',
    description: 'Hydrogen atoms',
    expression: MS.struct.generator.atomGroups({
      'atom-test': MS.core.rel.eq([MS.acp('elementSymbol'), MS.es('H')]),
    }) as ScriptExpression,
  },
];

/** A keyword's registry name: lower case, singular (`Ligands` → `ligand`, `ions` → `ion`). */
export function keywordName(text: string, known: (name: string) => boolean): string | undefined {
  const lower = text.trim().toLowerCase();
  if (known(lower)) return lower;
  if (lower === 'hydrogen' && known('hydrogens')) return 'hydrogens';
  if (lower.endsWith('s') && known(lower.slice(0, -1))) return lower.slice(0, -1);
  if (lower === 'nonstandard' && known('non-standard')) return 'non-standard';
  return undefined;
}
