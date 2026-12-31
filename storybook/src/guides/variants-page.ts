/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app of the guide "An app of your own around a molecule", as its slides use it.

import variants from 'virtual:packed-app/p53-variants';
import type { PageOf } from './packed-page.js';

export interface VariantsState {
  /** What is made so far: the picture alone, with the table, with the plot and its filters. */
  readonly made: 'picture' | 'table' | 'all';
  readonly filter?: 'all' | 'families' | 'dna' | 'zinc';
  readonly position?: number;
  /** On the cover: the picture, with nothing else of the page. */
  readonly bare?: boolean;
}

/** `examples/p53-variants`. */
export const VariantsPage: PageOf<VariantsState> = {
  title: 'Where p53 breaks',
  address: variants.modules.address,
  first: { made: 'all' },
  css: `
html[data-made='picture'] .data, html[data-made='picture'] header, html[data-made='picture'] footer { display: none; }
html[data-made='picture'] main { grid-template-columns: minmax(0, 1fr); padding: 0; } html[data-made='picture'] .structure { border-radius: 0; }
html[data-made='picture'] .hint { display: none; }
html[data-made='table'] :is(#filters, .plot) { display: none; }
html[data-bare] :is(#card, #all) { display: none; } html[data-bare] body { background: var(--stage); }`,
  isFilled: (page) => !!page.querySelector('#rows tr'),
  apply(page, { made, bare, filter = 'all', position }) {
    page.documentElement.dataset.made = made;
    page.documentElement.toggleAttribute('data-bare', !!bare);
    const isAt = (query: string) => !!page.querySelector(query);
    if (!isAt(`[data-id="${filter}"][aria-pressed="true"]`))
      page.querySelector<HTMLElement>(`[data-id="${filter}"]`)?.click();
    if (position === undefined) page.querySelector<HTMLElement>('#card .close')?.click();
    else if (!isAt(`tr.selected[data-n="${position}"]`))
      page.querySelector<HTMLElement>(`tr[data-n="${position}"] button`)?.click();
  },
};
