/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page of `examples/struct-own-build`, made by its own `start` in the guide itself: no copy, nothing packed.

import { type Child, onCleanup } from '@molstar/ui/dom';
import html from '@molstar/struct-own-build-example/src/index.html?raw';
import structure from '../../../data/examples/1tup.bcif?url&no-inline';
import chromosomes from '../../../data/examples/grch38.chrom.sizes?url&no-inline';
import genes from '../../../data/examples/p53-targets.tsv?url&no-inline';
import { GuideFrame, type SlideOf } from './guide-frame.js';

export interface OwnDataSlide extends SlideOf<OwnDataPage> {
  /** The gene chosen on the page, by its own button. */
  readonly gene?: string;
}

/** The page fills its place here: on its own it is as long as it needs. */
const Fit = `
.gt-cover .gt-app:has(.own-page) { left: 46%; } .gt-cover:has(.own-page) .gt-slide h2 { font-size: clamp(34px, 4.6vw, 84px); } .gt-cover:has(.own-page) .gt-slide { right: 56%; }
.gt-side .own-page h1, .gt-side .own-page h1 + p { display: none; }
.own-page { height: 100%; }
.own-page .page { height: 100%; min-height: 0; padding: 18px 20px; gap: 10px; font-size: 14px; }
.own-page .page #viewer { flex: 1; min-height: 0; height: auto; }
@media (max-width: 820px) { .own-page .page { padding: 12px; } .own-page .page > p:first-of-type { display: none; } }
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
    const { start } = await import('@molstar/struct-own-build-example/start');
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
    void this.made.then(([{ plugin }]) =>
      requestAnimationFrame(() => setTimeout(() => void plugin.commands.run('camera.reset', {}), 150)),
    );
  }

  private press() {
    const buttons = [...this.element.querySelectorAll<HTMLButtonElement>('#genes button')];
    buttons.find((b) => b.textContent === this.gene && b.getAttribute('aria-pressed') !== 'true')?.click();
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
