/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed } from './embed.js';

/** The notebook's page: its canvas, its field for a selection, its examples and its button. */
export async function start(file = '../../../data/examples/1cbs_full.bcif') {
  const view = await embed('structure', file);
  const field = document.querySelector<HTMLInputElement>('#selection')!;
  const said = document.querySelector('#said')!;
  const color = async () => {
    said.textContent = await view.color(field.value, '#c2410c');
  };
  field.form!.addEventListener('submit', (e) => {
    e.preventDefault();
    void color();
  });
  for (const example of document.querySelectorAll<HTMLButtonElement>('.examples button')) {
    example.onclick = () => {
      field.value = example.textContent!;
      void color();
    };
  }
  document.querySelector<HTMLButtonElement>('#closer')!.onclick = async () => {
    said.textContent = (await view.command('pocketview organic')).message ?? '';
  };
  return [view] as const;
}
