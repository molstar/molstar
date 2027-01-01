/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page of `examples/p53-genome`, made by its own `start` in the guide itself: no copy, nothing packed.

import { type Child, onCleanup } from '@molstar/ui/dom';
import html from '@molstar/p53-genome-example/src/index.html?raw';
import structure from '../../../data/examples/1tup.bcif?url&no-inline';
import chromosomes from '../../../data/examples/grch38.chrom.sizes?url&no-inline';
import genes from '../../../data/examples/p53-targets.tsv?url&no-inline';
import { GuideFrame, type SlideOf } from './guide-frame.js';

export interface OwnDataSlide extends SlideOf<OwnDataPage> {
  /** The gene chosen on the page, by its own button. */
  readonly gene?: string;
}

/** The page fills its place here; beside the words of a slide its own title is left out. */
const Fit = `
.own-page, .own-page .page { height: 100%; }
.gt-side .own-page .head { display: none; }
@media (min-width: 821px) { .gt-cover .gt-app:has(.own-page) { left: 40%; padding: 4vh 2.5vw 4vh 0; } .gt-cover:has(.own-page) .gt-slide { right: 60%; } }
.gt-cover:has(.own-page) .gt-slide h2 { font-size: clamp(34px, 4.4vw, 80px); }
.gt-cover .gt-window:has(.own-page) { border: 1px solid var(--line); border-radius: 12px; }
@media (max-width: 820px) { .gt-app:has(.own-page) { height: auto !important; } .own-page, .own-page .page, .gt-window:has(.own-page) { height: auto; } }
`;

export class OwnDataPage {
  private readonly made: ReturnType<OwnDataPage['start']>;
  private gene?: string;

  constructor(readonly element: HTMLElement) {
    const page = new DOMParser().parseFromString(html, 'text/html');
    const style = document.createElement('style');
    style.textContent = page.querySelector('style')!.textContent + Fit;
    element.replaceChildren(style, page.querySelector('.page')!);
    this.made = this.start();
  }

  private async start() {
    // (the slides are there before Mol* is)
    const { start } = await import('@molstar/p53-genome-example/start');
    // the page finds its places by id: they are in the document by now
    const made = await start({ structure, genes, chromosomes });
    this.element.dataset.shown = '';
    this.press();
    return made;
  }

  /** The gene a slide speaks of, pressed as a reader would; none leaves the page as it is. */
  show(gene?: string) {
    this.gene = gene;
    this.press();
    // another place on the slide: framed again once it is laid out
    void this.made.then(([{ reset }]) => requestAnimationFrame(() => setTimeout(() => void reset(), 150)));
  }

  private press() {
    const buttons = [...this.element.querySelectorAll<HTMLButtonElement>('#genes button')];
    buttons
      .find((b) => b.querySelector('.name')!.textContent === this.gene && b.getAttribute('aria-pressed') !== 'true')
      ?.click();
  }

  async dispose() {
    for (const m of await this.made) await m.dispose();
  }
}

/** The guide: its slides beside the page, which has the gene chosen that a slide speaks of. */
export function OwnDataView(props: { slides: readonly OwnDataSlide[] }): Child {
  const element = document.createElement('div');
  element.className = 'own-page';
  const page = new OwnDataPage(element);
  onCleanup(() => void page.dispose());
  return (
    <GuideFrame
      slides={props.slides}
      app={page}
      show={(s) => page.show(s.gene)}
      kindOf={(s) => (s.layout === 'side' || s.layout === 'app' ? 'The page is live, and the code is its own.' : '')}
    >
      <div class="gt-window">{element}</div>
    </GuideFrame>
  );
}
