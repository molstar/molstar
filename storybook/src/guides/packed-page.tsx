/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The packed app in a window beside the slides: the very page the command made, unchanged. A slide asks for how much of
// it there is yet and what is picked, and that is done as a reader would, by its own buttons.

import { type Child, onCleanup } from '@molstar/ui/dom';
import { GuideFrame, type SlideOf } from './guide-frame.js';

/** As wide as it is laid out in the window; scaled to its place. */
const Width = { side: 1000, whole: 1280 };
/** The least height it fits in without scrolling. */
const Height = 720;

export interface PageState {
  /** What is made so far: the picture alone, with the table, with the plot and its filters. */
  readonly made: 'picture' | 'table' | 'all';
  readonly filter?: 'all' | 'families' | 'dna' | 'zinc';
  readonly position?: number;
  /** On the cover: the picture, with nothing else of the page. */
  readonly bare?: boolean;
}

/** Hides what is not made yet. */
const Growth = `
html[data-made='picture'] .data, html[data-made='picture'] header, html[data-made='picture'] footer { display: none; }
html[data-made='picture'] main { grid-template-columns: minmax(0, 1fr); padding: 0; } html[data-made='picture'] .structure { border-radius: 0; }
html[data-made='picture'] .hint { display: none; }
html[data-made='table'] :is(#filters, .plot) { display: none; }
html[data-bare] #card { display: none; } html[data-bare] body { background: var(--stage); }`;

export class PackedPage {
  readonly frame = document.createElement('iframe');
  private state: PageState = { made: 'all' };
  private isWide = false;

  constructor(address: string) {
    this.frame.title = 'Where p53 breaks';
    this.frame.src = address;
    this.frame.addEventListener('load', () => {
      const style = this.page!.createElement('style');
      style.textContent = Growth;
      this.page!.head.append(style);
      // (the page fills itself once its data is read)
      const filled = new MutationObserver(() => {
        if (!this.page?.querySelector('#rows tr')) return;
        filled.disconnect();
        this.apply();
      });
      filled.observe(this.page!.body, { childList: true, subtree: true });
      this.apply();
      void this.reveal();
    });
  }

  /** The page is seen once it is laid out for its slide and its picture is drawn; a page that fails, after a while. */
  private async reveal() {
    type Shown = Element & { molstar?: { app?: { ready?: Promise<unknown> } } };
    const { page } = this;
    const wait = (ms: number) => new Promise((r) => setTimeout(r, ms));
    const drawn = async () => {
      let app: { ready?: Promise<unknown> } | undefined;
      while (page === this.page) {
        app = [...(page?.querySelectorAll<Shown>('*') ?? [])].find((e) => e.molstar)?.molstar?.app;
        if (app && page?.querySelector('#rows tr')) break;
        await wait(50);
      }
      await app?.ready;
      // (its first frames)
      await wait(150);
    };
    await Promise.race([drawn().catch(() => {}), wait(20_000)]);
    if (page === this.page) this.frame.dataset.shown = '';
  }

  private get page() {
    return this.frame.contentDocument;
  }

  show(state: PageState, isWide: boolean) {
    this.state = state;
    this.isWide = isWide;
    this.fit();
    this.apply();
  }

  fit() {
    const box = this.frame.parentElement;
    if (!box?.clientWidth) return;
    // (on a phone the page is as on a phone)
    const { clientWidth, clientHeight } = box;
    const least = Math.max(Width[this.isWide ? 'whole' : 'side'], (Height * clientWidth) / clientHeight);
    const width = clientWidth < 500 ? clientWidth : Math.max(clientWidth, least);
    const scale = box.clientWidth / width;
    this.frame.style.width = `${width}px`;
    this.frame.style.height = `${box.clientHeight / scale}px`;
    this.frame.style.transform = `scale(${scale})`;
  }

  private apply() {
    const { page } = this;
    const { made, bare, filter = 'all', position } = this.state;
    const pill = page?.querySelector<HTMLElement>(`[data-id="${filter}"]`);
    if (!page || !pill || !page.querySelector('#rows tr')) return;
    page.documentElement.dataset.made = made;
    page.documentElement.toggleAttribute('data-bare', !!bare);
    const isAt = (query: string) => !!page.querySelector(query);
    if (!isAt(`[data-id="${filter}"][aria-pressed="true"]`)) pill.click();
    if (position === undefined) page.querySelector<HTMLElement>('#card .close')?.click();
    else if (!isAt(`tr.selected[data-n="${position}"]`))
      page.querySelector<HTMLElement>(`tr[data-n="${position}"] button`)?.click();
  }
}

export function PageWindow(props: { page: PackedPage }): Child {
  const box = (<div class="gt-window">{props.page.frame}</div>) as HTMLElement;
  const sized = new ResizeObserver(() => props.page.fit());
  sized.observe(box);
  onCleanup(() => sized.disconnect());
  return box;
}

/** A guide whose app is the packed page; a slide without a state of it leaves it as it was. */
export function PackedGuide(props: {
  slides: readonly (SlideOf<PackedPage> & { readonly app?: PageState })[];
  address: string;
}): Child {
  const page = new PackedPage(props.address);
  return (
    <GuideFrame
      slides={props.slides}
      app={page}
      show={(s) => s.app && page.show(s.app, s.layout === 'app')}
      kindOf={(s) => (s.layout === 'side' || s.layout === 'app' ? 'The app is live, and packed by the command.' : '')}
    >
      <PageWindow page={page} />
    </GuideFrame>
  );
}
