/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed } from './embed.js';

/** The page, its figure and its sidebar; the page's button turns them all. */
export async function start(file = '../../../data/examples/1cbs_full.bcif', theme: 'light' | 'dark' = 'light') {
  const page = document.querySelector<HTMLElement>('.page')!;
  const button = page.querySelector<HTMLElement>('#theme')!;
  const turn = (to: 'light' | 'dark') => {
    page.dataset.page = theme = to;
    button.textContent = to === 'light' ? 'Dark' : 'Light';
  };
  turn(theme);
  const caption = page.querySelector('figcaption p')!.cloneNode(true) as HTMLElement;
  for (const mark of caption.querySelectorAll('sup')) mark.remove();
  const figure = await embed(file, () => caption.textContent!.replace(/\s+/g, ' ').trim());
  // the panel follows the color behind it
  button.onclick = () => turn(theme === 'light' ? 'dark' : 'light');
  page.querySelector<HTMLElement>('#view')!.onclick = () => figure.panel.show({ section: 'camera' });
  return [figure];
}
