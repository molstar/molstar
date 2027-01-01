/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The three pages of the guide "From the viewer to an app", as its slides use them: the viewer with the scene, the page it
// exported, and the app that was made of that.

import tour from 'virtual:packed-app/gramicidin-tour';
import type { PageOf } from './packed-page.js';

export interface TourState {
  readonly page: 'viewer' | 'exported' | 'app';
  /** Of the app; from 0. */
  readonly step?: number;
  /** The viewer's Export, open at Web page. */
  readonly isExport?: boolean;
  readonly bare?: boolean;
}

const wait = (ms: number) => new Promise((r) => setTimeout(r, ms));
const pressed = (page: Document, words: string) => {
  const isIt = (b: HTMLElement) => (b.ariaLabel ?? b.textContent)?.trim() === words;
  const button = [...page.querySelectorAll<HTMLElement>('button')].find(isIt);
  if (button && button.ariaExpanded !== 'true' && button.ariaSelected !== 'true') button.click();
};

/** `examples/gramicidin-tour`. */
export const TourPage: PageOf<TourState> = {
  title: 'A tunnel made of two',
  address: ({ page }) => ({ viewer: tour.viewer, exported: tour.exported, app: tour.app.address })[page],
  first: { page: 'app' },
  css: `
html[data-bare] :is(main, #steps, #chain, footer, #back) { display: none; }
/* (Mol* takes the page's color: the cover's) */
html[data-bare] body { display: block; min-height: 0; background: light-dark(#eceff1, #1a222a); }
html[data-bare] .stage { height: 100vh; } html[data-bare] #picture { inset: 0; }`,
  isFilled: (page) => !!page.querySelector('#steps button, mvs-story, [aria-label="Story"]'),
  async apply(page, { step, isExport, bare }) {
    page.documentElement.toggleAttribute('data-bare', !!bare);
    if (step !== undefined)
      page.querySelector<HTMLElement>(`#steps button:nth-child(${step + 1}):not([aria-current="step"])`)?.click();
    if (isExport === undefined) return;
    // (the viewer opens the story by itself once the scene is there: not over what is asked for here)
    const isOpen = () => page.querySelector('[aria-label="Close Story"], [aria-label="Export"][aria-selected="true"]');
    for (let i = 0; i < 100 && !isOpen(); i++) await wait(50);
    pressed(page, isExport ? 'Export' : 'Story');
    await wait(300);
    if (!isExport) return;
    // (its first section, closed: the page's is in sight)
    [...page.querySelectorAll<HTMLElement>('[aria-expanded="true"]')]
      .find((b) => b.textContent?.trim() === 'Image')
      ?.click();
    pressed(page, 'Web page');
  },
  kindOf: ({ page }) =>
    page === 'app' ? undefined : page === 'viewer' ? 'The viewer is live.' : 'The page is live, as it was exported.',
  drawn: (page) => (page.querySelector('mvs-story, canvas') ? wait(1500) : undefined),
};
