/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app of the guide "A presentation with live molecules", as its slides use it: a slide of the talk, by its address.

import talk from 'virtual:packed-app/imatinib-talk';
import type { PageOf } from './packed-page.js';

export interface TalkState {
  /** The `id` of the talk's slide. */
  readonly slide: string;
  /** On the cover: the picture, with nothing else of the slide. */
  readonly bare?: boolean;
}

/** `examples/imatinib-talk`. */
export const TalkPage: PageOf<TalkState> = {
  title: 'The bond that went missing',
  address: talk.modules.address,
  first: { slide: 'title' },
  css: `
html[data-bare] :is(.words, nav, footer) { display: none; } html[data-bare] { --from: 0%; }`,
  isFilled: (page) => !!page.querySelector('.slide.now'),
  apply(page, { slide, bare }) {
    page.documentElement.toggleAttribute('data-bare', !!bare);
    if (page.querySelector('.slide.now')?.id !== slide) page.location.hash = slide;
  },
  // (a slide has its still at once)
  drawn: () => Promise.resolve(),
};
