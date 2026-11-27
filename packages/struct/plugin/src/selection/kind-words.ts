/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The words a selection of any kind is told in (plugin › Selection › A selection of any kind, Consumers): why a
// structure reader has nothing, and each level's name, singular and plural (the level menu's words). Small and shared
// by the plugin's commands and the viewer's views; never a plural made by adding an "s".

import type { Granularity } from './types.js';

/**
 * Why a structure reader has nothing over other kinds only: "Select atoms first (the selection is 1 volume cell)". No
 * verb on the count: one item, many and several kinds read alike ("… is 14 volume cells · 1 shape").
 */
export function noAtomsReason(others: string): string {
  return `Select atoms first (the selection is ${others})`;
}

const Base = {
  element: ['atom', 'atoms'],
  residue: ['residue', 'residues'],
  'secondary-structure': ['secondary structure element', 'secondary structure elements'],
  chain: ['chain', 'chains'],
  entity: ['entity', 'entities'],
  model: ['model', 'models'],
  structure: ['structure', 'structures'],
  operator: ['operator', 'operators'],
} as const;
const every = ([one, many]: readonly [string, string]) =>
  [`${one} in every instance`, `${many} in every instance`] as const;

/** Each structure level's words: one, many (the level menu's; All instances' "in every instance"). */
export const LevelWords: Readonly<Record<Granularity, readonly [one: string, many: string]>> = {
  ...Base,
  'element-instances': every(Base.element),
  'residue-instances': every(Base.residue),
  'chain-instances': every(Base.chain),
};
