/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed, type Picked } from './embed.js';

/** One letter an amino acid; what is none of them (DNA, water, zinc) is no variant. */
const Letters: Readonly<Record<string, string>> = {
  ALA: 'A',
  ARG: 'R',
  ASN: 'N',
  ASP: 'D',
  CYS: 'C',
  GLN: 'Q',
  GLU: 'E',
  GLY: 'G',
  HIS: 'H',
  ILE: 'I',
  LEU: 'L',
  LYS: 'K',
  MET: 'M',
  PHE: 'F',
  PRO: 'P',
  SER: 'S',
  THR: 'T',
  TRP: 'W',
  TYR: 'Y',
  VAL: 'V',
};

/** To alanine; an alanine itself to glycine. */
const variantOf = ({ name, number }: Picked) => `${Letters[name]}${number}${name === 'ALA' ? 'G' : 'A'}`;

/** The page: the structure, the table of variants that follows what is picked, the order to copy. */
export async function start(file = '../../../data/examples/1tup.bcif', theme: 'light' | 'dark' = 'light') {
  const page = document.querySelector<HTMLElement>('.page')!;
  const at = <T extends HTMLElement>(id: string) => page.querySelector<T>(`#${id}`)!;
  const turn = (to: 'light' | 'dark') => {
    page.dataset.page = theme = to;
    at('theme').textContent = to === 'light' ? 'Dark' : 'Light';
  };
  turn(theme);
  at('theme').onclick = () => turn(theme === 'light' ? 'dark' : 'light');

  // a note is the variant's: it is there again when the residue is picked again
  const notes = new Map([
    ['K120A', 'Base contact in the major groove'],
    ['R248A', 'Reaches into the minor groove'],
    ['R273A', 'Holds the backbone phosphate'],
  ]);
  const rows = new Map<string, HTMLTableRowElement>();
  let scan: Awaited<ReturnType<typeof embed>> | undefined;
  const row = (variant: string, from: () => Picked) => {
    const tr = document.createElement('tr');
    const name = Object.assign(document.createElement('th'), { scope: 'row', textContent: variant });
    const note = Object.assign(document.createElement('input'), {
      value: notes.get(variant) ?? '',
      placeholder: 'Why this one',
      oninput: () => void notes.set(variant, note.value),
    });
    const drop = Object.assign(document.createElement('button'), {
      type: 'button',
      textContent: '✕',
      onclick: () => void scan?.drop(from()),
    });
    note.setAttribute('aria-label', `Note for ${variant}`);
    drop.setAttribute('aria-label', `Leave out ${variant}`);
    for (const cell of [note, drop]) tr.insertCell().append(cell);
    tr.prepend(name);
    return tr;
  };
  let now = new Map<string, Picked>();
  const show = (residues: readonly Picked[]) => {
    now = new Map(residues.filter((r) => r.name in Letters).map((r) => [variantOf(r), r]));
    for (const variant of now.keys())
      if (!rows.has(variant))
        rows.set(
          variant,
          row(variant, () => now.get(variant)!),
        );
    // a row stays the one it was: a note being typed keeps its caret
    const list = at<HTMLTableSectionElement>('variants');
    for (const tr of [...list.rows]) if (![...now.keys()].some((v) => rows.get(v) === tr)) tr.remove();
    [...now.keys()].forEach((v, i) => {
      const tr = rows.get(v)!;
      if (list.rows[i] !== tr) list.insertBefore(tr, list.rows[i] ?? null);
    });
    at('count').textContent = now.size === 1 ? '1 variant' : `${now.size} variants`;
    at('none').hidden = now.size > 0;
    at<HTMLButtonElement>('copy').disabled = now.size === 0;
  };

  scan = await embed(file, show);
  at('copy').onclick = async () => {
    const lines = [...now.keys()].map((v) => [v, notes.get(v)].filter(Boolean).join('\t'));
    await navigator.clipboard.writeText(['p53 core domain, numbering of PDB 1TUP', ...lines].join('\n'));
    at('copy').textContent = 'Copied';
    setTimeout(() => (at('copy').textContent = 'Copy order'), 1500);
  };
  // where the plan starts: three that touch the DNA
  await scan.select('B:120, B:248, B:273');
  return [scan];
}
