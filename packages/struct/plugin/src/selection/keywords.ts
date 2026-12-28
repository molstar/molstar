/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Paul Pillot <paul.pillot@tandemai.com>
 */

// The keyword registry's built-in set (plugin › Targets › Resolution): each a name, a description and an expression,
// the engine's queries where it has them. A feature adds its own (`StructFeature.targets.keywords`). Read in any case
// and number (`Ligands`, `ions`).

import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { all } from '@molstar/engine/state/queries/structure/basic';
import { disulfideBridges, nosBridges } from '@molstar/engine/state/queries/structure/bond';
import {
  complement,
  covalentlyBonded,
  covalentlyBondedComponent,
  covalentlyOrMetallicBonded,
  surroundingAtoms,
  surroundingLigands,
  surroundings,
  wholeResidues,
} from '@molstar/engine/state/queries/structure/manipulate';
import { aromaticRing, nonStandardPolymer, ring } from '@molstar/engine/state/queries/structure/residue';
import {
  backbone,
  beta,
  helix,
  sidechain,
  sidechainWithTrace,
  trace,
} from '@molstar/engine/state/queries/structure/structure';
import {
  branched,
  coarse,
  ion,
  ligand,
  ligandPlusConnected,
  lipid,
  nucleic,
  polymer,
  protein,
  water,
} from '@molstar/engine/state/queries/structure/type';
import type { ScriptExpression, TargetKeyword } from './types.js';

const kw = (
  name: string,
  description: string,
  query: {
    readonly expression: unknown;
    readonly referencesCurrent?: boolean;
    readonly ensureCustomProperties?: TargetKeyword['ensure'];
  },
): TargetKeyword => ({
  name,
  description,
  expression: query.expression as ScriptExpression,
  // v5's queries of the current selection read the live selection (plugin › Targets › Resolution)
  ...(query.referencesCurrent ? { ofSelection: true } : {}),
  // what v5's query attaches before it runs (the secondary structure)
  ...(query.ensureCustomProperties ? { ensure: query.ensureCustomProperties } : {}),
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
  // the rest of v5's `StructureSelectionQueries` (its query, built as v5 builds it), but `current` (`selection`)
  kw('trace', 'The polymer trace (CA, P; coarse spheres)', trace),
  kw('sidechain-with-trace', 'Side chains with the trace', sidechainWithTrace),
  // the secondary structure, attached first on a command's path (`prepare`: plugin › Targets › Resolution)
  kw('helix', 'Helices', helix),
  kw('sheet', 'Beta strands and sheets', beta),
  kw('ring', 'Rings in residues', ring),
  kw('aromatic-ring', 'Aromatic rings in residues', aromaticRing),
  kw('disulfide-bridge', 'Disulfide bridges', disulfideBridges),
  kw('nos-bridge', 'NOS bridges', nosBridges),
  kw('ligand-with-connected', 'Ligands with the residues bonded to them', ligandPlusConnected),
  kw('surroundings', 'Residues within 5 Å of the selection', surroundings),
  kw('surrounding-ligands', 'Ligands within 5 Å of the selection', surroundingLigands),
  kw('surrounding-atoms', 'Atoms within 5 Å of the selection', surroundingAtoms),
  kw('complement', 'Everything not selected', complement),
  kw('covalently-bonded', 'Residues covalently bonded to the selection', covalentlyBonded),
  kw(
    'covalently-or-metallic-bonded',
    'Residues with a covalent or metallic bond to the selection',
    covalentlyOrMetallicBonded,
  ),
  kw('bonded-component', 'The covalently bonded component of the selection', covalentlyBondedComponent),
  kw('whole-residues', 'The selection as whole residues', wholeResidues),
  {
    name: 'hydrogens',
    description: 'Hydrogen atoms (H, D and T)',
    expression: MS.struct.generator.atomGroups({
      'atom-test': MS.core.rel.eq([MS.acp('atomicNumber'), 1]),
    }) as ScriptExpression,
  },
];

/** A keyword's registry name: lower case, singular (`Ligands` → `ligand`, `ions` → `ion`). */
export function keywordName(text: string, known: (name: string) => boolean): string | undefined {
  // words apart as one keyword: `aromatic rings` → `aromatic-ring`
  const lower = text.trim().toLowerCase().replace(/\s+/g, '-');
  if (known(lower)) return lower;
  if (lower === 'hydrogen' && known('hydrogens')) return 'hydrogens';
  if (lower.endsWith('s') && known(lower.slice(0, -1))) return lower.slice(0, -1);
  if (lower === 'nonstandard' && known('non-standard')) return 'non-standard';
  return undefined;
}
