/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app of the guide "Send it, or put it on the web", as its slides use it.

import exhibit from 'virtual:packed-app/hemoglobin-exhibit';
import type { PageOf } from './packed-page.js';

export interface ExhibitState {
  readonly place: 'lungs' | 'muscle';
  readonly view: 'whole' | 'iron' | 'gap';
  readonly bare?: boolean;
}

/** `examples/hemoglobin-exhibit`. */
export const ExhibitPage: PageOf<ExhibitState> = {
  title: 'How blood lets go of oxygen',
  address: exhibit.modules.address,
  first: { place: 'lungs', view: 'whole' },
  css: `
html[data-bare] :is(main, #places, footer) { display: none; }
html[data-bare] body { display: block; min-height: 0; } html[data-bare] .stage { height: 100vh; }`,
  isFilled: (page) => !!page.querySelector('#places button'),
  apply(page, { place, view, bare }) {
    page.documentElement.toggleAttribute('data-bare', !!bare);
    for (const id of [place, view])
      page.querySelector<HTMLElement>(`[data-id="${id}"]:not([aria-pressed="true"])`)?.click();
  },
};
