/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app of the guide "Only what the app needs", as its slides use it: the article behind its still, or one of the pages
// whose picture is drawn at once.

import helix from 'virtual:packed-app/double-helix';
import type { HelixWay } from '../../.storybook/packed-app.js';
import type { PageOf } from './packed-page.js';

export interface HelixState {
  readonly way: 'still' | HelixWay;
  readonly bare?: boolean;
}

const isMounted = (e: Element & { molstar?: unknown }) => !!e.molstar;

/** `examples/double-helix`. */
export const HelixPage: PageOf<HelixState> = {
  title: 'The double helix',
  address: ({ way }) => (way === 'still' ? helix.page : helix.ways[way]).address,
  first: { way: 'still' },
  css: `
html[data-bare] :is(h1, .lead, .text, figcaption, footer, #still span) { display: none; }
html[data-bare] article { display: block; max-width: none; padding: 0; } html[data-bare] figure { margin: 0; }
html[data-bare] .stage { height: 100vh; border-radius: 0; background: none; } html[data-bare], html[data-bare] body { background: none; }
html[data-bare] #still { padding: 5vh 0; }`,
  isFilled: (page) => !!page.querySelector('#ladder button'),
  apply: (page, { bare }) => void page.documentElement.toggleAttribute('data-bare', !!bare),
  drawn(page, { way }) {
    if (way === 'still') return Promise.resolve();
    const picture = page.getElementById('picture')!;
    // (a canvas says so by its first drawing)
    return isMounted(picture) || picture.querySelector('canvas') ? new Promise((r) => setTimeout(r, 1200)) : undefined;
  },
};
