/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The molecules of the talk: what the one picture shows on each slide that has it.

import {
  background, color, createMount, distance, focus, label, Parts, rotate, show, structure, superpose, tooltip,
} from 'molstar'; // biome-ignore format: a list
import { Potency } from './numbers.js';

const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const [fold, imatinib, ponatinib, lost, holds] = ['--fold', '--imatinib', '--ponatinib', '--lost', '--holds'].map(css);

const inA = (residues, atom) => ({ chain: 'A', residue: residues, atom });
/** What holds a drug: an atom of the kinase, and the one it meets in imatinib and in ponatinib. */
const Holds = [
  [318, 'N', 'N3', 'N1'],
  [315, 'OG1', 'N13'],
  [286, 'OE2', 'N21', 'N2'],
  [381, 'N', 'O29', 'O1'],
  [360, 'O', 'N51', 'N4'],
  [361, 'O', 'N51', 'N4'],
];
const holders = { chain: 'A', residues: Holds.map(([residue]) => residue) };
const sti = 'chain A and resn STI';
const pon = 'chain A and resn 0LI';
/** The small half on top, and turned so that every bond is seen. */
const upright = [rotate('x', -117), rotate('y', -76), rotate('z', -41)];
const from = [0, 0, 1];
/** Of the pocket, the same on every slide: along the drug, residue 315 above it. */
const close = [0.6, 0.7, 0.3];

// #region kinases
// ABL with imatinib, and the mutant with ponatinib laid on it
const abl = (...parts) => structure({ entry: '2hyy', type: 'model' }, upright, parts);
const mutant = (...parts) =>
  structure({ entry: '3ik3', type: 'model' }, superpose('2hyy', { from: 'chain A', to: 'chain A' }), parts);

const ribbon = (opacity = 1) => show('cartoon', 'chain A and polymer', { color: fold, opacity });
const isoleucine = (type) => show(type, inA(315), { color: lost });
// #endregion

const bonds = (drug, size) =>
  Holds.map(([residue, atom, first, second]) => {
    const other = drug === sti ? first : second;
    return other && distance(inA(residue, atom), `${drug} and name ${other}`, { size });
  });

const Pictures = {
  whole: () => abl(ribbon(), show('spacefill', sti, { color: imatinib }), focus('chain A and polymer', { radius: 0, from })),
  // #region six-bonds
  pocket: () =>
    abl(
      ribbon(0.18),
      show('sticks', holders, { carbons: holds }),
      show('sticks', inA(315), { carbons: lost }),
      label('Thr 315', inA(315), { color: lost, size: 1.4 }),
      show('sticks', sti, { carbons: imatinib }),
      bonds(sti, 1.1),
      focus([sti, holders], { radius: 0, from: close }),
    ),
  // #endregion
  clash: () => [
    abl(
      show('sticks', sti, { carbons: imatinib }),
      show('spacefill', sti, { color: imatinib, opacity: 0.4 }),
      focus([sti, inA(315)], { radius: 0, from: close }),
    ),
    mutant(ribbon(0.18), isoleucine('spacefill')),
  ],
  past: () => [
    abl(ribbon(0.18)),
    mutant(
      isoleucine('spacefill'),
      show('sticks', holders, { carbons: holds }),
      show('sticks', pon, { carbons: ponatinib }),
      bonds(pon, 1.1),
      focus([pon, holders], { radius: 0, from: close }),
    ),
  ],
  mutants: () => [
    mutant(show('sticks', pon, { carbons: ponatinib })),
    abl(
      ribbon(),
      show('spacefill', { chain: 'A', residues: Potency.map((p) => p.residue).filter(Boolean) }, { color: holds }),
      color(lost, inA(315)),
      focus('chain A and polymer', { radius: 0, from }),
    ),
  ],
}; // biome-ignore format: as it is read

const Drugs = { STI: 'Imatinib', '0LI': 'Ponatinib' };
const nameOf = ({ at }) =>
  at?.name && (Drugs[at.name] ?? `${at.name[0]}${at.name.slice(1).toLowerCase()} ${at.residue}`);

// Mol*'s axes and scale bar have no part in a talk
const off = { name: 'off', params: {} };
const settings = { overrides: { device: { cameraHelper: { axes: off, scale: off } } } };
const mount = createMount([Parts], { config: { settings } });

let mounted;
const first = new Promise((r) => (mounted = r));

// #region one-picture
/** One picture for the whole talk: a slide says what it shows, and the camera moves there from the slide before. */
let view;
export async function showPicture(name) {
  const parts = [background('transparent'), tooltip(nameOf), Pictures[name]()];
  if (view) await view.update(parts);
  else view = mount('picture', parts, { name: 'The kinase ABL and its drugs' });
  mounted(view);
  const { ok, issues } = await view.ready;
  if (!ok) throw new Error(issues.map((i) => i.message).join('\n')); // the still stays
}
// #endregion

/** A residue lights up in the picture. */
export async function light(residue) {
  const plugin = await view?.plugin;
  plugin?.commands.run('hover.set', {
    surface: 'chart',
    target: residue ? { structure: '2hyy', chain: 'A', residue } : null,
  });
}
/** The residue that the pointer is on in the picture, once there is one. */
export const onPoint = async (fn) => (await first).on('hover', ({ at }) => fn(at?.residue));
