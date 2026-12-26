/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed } from './embed.js';

/** The page and the viewer in it; the page's button turns both. */
export async function start(file = '../../../data/examples/1cbs_full.bcif', theme: 'light' | 'dark' = 'light') {
  const page = document.querySelector<HTMLElement>('.page')!;
  page.dataset.page = theme;
  const viewer = await embed('viewer', file, theme);
  page.querySelector('button')!.onclick = () => {
    page.dataset.page = theme = theme === 'light' ? 'dark' : 'light';
    void viewer.setTheme(theme);
  };
  return [viewer];
}
