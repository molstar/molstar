/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed } from './embed.js';

/** What a level is good for, as a crystallographer reads it. */
const meaning = (sigma: number) =>
  sigma < 1
    ? 'Low: noise and solvent show beside the ligand.'
    : sigma <= 2
      ? 'The usual range to judge a fit in.'
      : sigma <= 3.5
        ? 'High: only well-ordered atoms stay covered.'
        : 'Very high: little of the map is left.';

/** The page: the ligand in its density, a verdict at the level it was judged at. */
export async function start(
  structure = '../../../data/examples/1cbs_full.bcif',
  theme: 'light' | 'dark' = 'light',
  map?: string,
) {
  const page = document.querySelector<HTMLElement>('.page')!;
  const at = <T extends HTMLElement>(id: string) => page.querySelector<T>(`#${id}`)!;
  const turn = (to: 'light' | 'dark') => {
    page.dataset.page = theme = to;
    at('theme').textContent = to === 'light' ? 'Dark' : 'Light';
  };
  turn(theme);
  at('theme').onclick = () => turn(theme === 'light' ? 'dark' : 'light');

  const review = await embed(structure, map);
  const { level } = review;
  level.value.subscribe((sigma) => (at('meaning').textContent = sigma === undefined ? '' : meaning(sigma)));
  level.status.subscribe((s) => {
    for (const b of page.querySelectorAll<HTMLButtonElement>('.verdicts button')) b.disabled = s === 'absent';
  });
  at('failed').textContent = review.failed ?? '';

  // a verdict keeps its level: pressed, the map is back at it
  page.querySelector<HTMLElement>('.verdicts')!.onclick = (e) => {
    const verdict = (e.target as HTMLElement).closest('button')?.textContent;
    const sigma = level.value.value;
    if (!verdict || sigma === undefined) return;
    const again = Object.assign(document.createElement('button'), {
      type: 'button',
      title: 'Show the map at this level again',
      onclick: () => void level.set(sigma),
    });
    again.append(
      Object.assign(document.createElement('b'), { textContent: verdict }),
      Object.assign(document.createElement('span'), { textContent: `at ${sigma.toFixed(2)} σ` }),
    );
    const item = document.createElement('li');
    item.append(again);
    at('log').prepend(item);
    at('none').hidden = true;
  };
  return [review];
}
