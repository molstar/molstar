/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mount } from '@molstar/struct-viewer/mount';
import { carrier } from './scene.js';

/** The picture beside the table of contacts: a row lights its residue, a residue clicked picks its row. */
export function start() {
  const view = mount('picture', carrier(), { name: 'The carrier protein CRABP-II holding retinoic acid' });
  const rows = [...document.querySelectorAll<HTMLButtonElement>('#contacts button')];
  const pick = (residue?: number) => {
    for (const row of rows) row.setAttribute('aria-pressed', String(Number(row.value) === residue));
    return view.update(carrier(residue));
  };
  for (const row of rows) row.addEventListener('click', () => void pick(Number(row.value)));
  view.on('click', ({ at }) => {
    // a click on nothing takes the light away
    if (!at || rows.some((row) => Number(row.value) === at.residue)) void pick(at?.residue);
  });
  return { view, pick };
}
