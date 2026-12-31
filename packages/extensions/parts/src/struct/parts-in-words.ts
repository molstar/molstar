/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Area } from '@molstar/core/util/areas-in-words';
import { typesAddress } from '@molstar/struct-plugin';
import * as own from './parts-only.js';

// The parts by name, for `describe({ can })`: what this package's entry exports, so none is left out and none is made up.

/** Each call as it is written, and what is to be known of it; tested: each is run, none is left out. */
export const PartExamples: Readonly<Record<string, readonly [code: readonly string[], note?: string]>> = {
  structure: [
    ["structure('1cbs', show('cartoon', 'polymer'))", "structure({ url: 'https://files.test/crn.cif' })"],
    'an id of the PDB',
  ],
  show: [["show('sticks', 'ligand', { color: 'orange', opacity: 0.5 })"]],
  color: [["color('red', { chain: 'A', residue: 45 })", "color({ theme: 'chain-id' })"]],
  label: [["label('Holds it', { chain: 'A', residue: 111 })", "label({ each: 'residue' }, 'resi 111+132')"]],
  tooltip: [
    ["tooltip('Holds it', { chain: 'A', residue: 111 })", 'tooltip((e) => e.label)', 'tooltip(false)'],
    'what the pointer finds',
  ],
  distance: [["distance({ residue: 1, atom: 'N' }, { residue: 1, atom: 'CA' })"]],
  angle: [["angle({ residue: 1, atom: 'N' }, { residue: 1, atom: 'CA' }, { residue: 1, atom: 'C' })"]],
  dihedral: [
    [
      "dihedral({ residue: 1, atom: 'N' }, { residue: 1, atom: 'CA' }, { residue: 1, atom: 'C' }, { residue: 2, atom: 'N' })",
    ],
  ],
  focus: [["focus('ligand')"]],
  spin: [['spin({ speed: 0.05 })'], 'turns a second'],
  background: [["background('white')"]],
  words: [["words({ name: 'pocket', select: 'resi 111+132', about: 'Holds the ligand' })"]],
  superpose: [["superpose('1cbs')"], 'in the structure that moves'],
  translate: [['translate([40, 0, 0])'], 'Å, in its structure'],
  rotate: [["rotate('y', 90)"], 'degrees, in its structure'],
  transform: [['transform({ translation: [40, 0, 0] })'], 'in its structure'],
  definePart: [
    [
      "definePart({ name: 'mine', async make({ run, structure }, type) { await run('representation.set', { target: { structure: structure.ref, chain: 'A' }, type }) } })",
    ],
    "a part of your own: const mine = …, then mine('putty') in a structure",
  ],
  toMVS: [['await toMVS(view)'], 'the picture as MolViewSpec'],
};

function wordsOf(name: string): string | undefined {
  const [code, note] = PartExamples[name] ?? [];
  return code && `${code.join(' or ')}${note ? `; ${note}` : ''}`;
}

export function partsInWords(): Area[] {
  const names = Object.entries(own).flatMap(([name, value]) => (typeof value === 'function' ? [name] : []));
  const types = typesAddress();
  const more = `Its arguments, with a line on each: ${types ?? 'its type, in @molstar/parts-extension'}`;
  return [
    {
      name: 'parts',
      about: `what a scene is written with: ${own.Parts.example}`,
      isBrief: true,
      entries: names.sort().map((name) => ({ name, about: wordsOf(name), more: [more] })),
    },
  ];
}
