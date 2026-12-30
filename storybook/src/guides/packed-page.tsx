/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The packed app in a window beside the slides: the very page the command made, unchanged. A slide asks for how much of
// it there is yet and what is picked, and that is done as a reader would, by its own buttons (`variants-page.ts`, `exhibit-page.ts`).

import { type Child, onCleanup } from '@molstar/ui/dom';
import { GuideFrame, type SlideOf } from './guide-frame.js';

/** As wide as it is laid out in the window; scaled to its place. */
const Width = { side: 1000, whole: 1280 };
/** The least height it fits in without scrolling. */
const Height = 720;

/** What a guide knows of its app: how a slide's wish is done in it. */
export interface PageOf<S> {
  readonly title: string;
  /** Of one page, or of the one that a state is in: another is loaded in its place. */
  readonly address: string | ((state: S) => string);
  readonly first: S;
  /** Rules of the guide's own: what is not made yet, or not on the cover. */
  readonly css: string;
  /** Whether the page has filled itself. */
  readonly isFilled: (page: Document) => boolean;
  readonly apply: (page: Document, state: S) => void;
  /** What of it is live, where that is not the packed app. */
  readonly kindOf?: (state: S) => string | undefined;
  /** When its picture is there, for a page that `molstar` did not mount; undefined: not yet. */
  readonly drawn?: (page: Document, state: S) => Promise<unknown> | undefined;
}

export class PackedPage<S = unknown> {
  readonly frame = document.createElement('iframe');
  private state: S;
  private isWide = false;
  private address = '';

  constructor(private readonly of: PageOf<S>) {
    this.state = of.first;
    this.frame.title = of.title;
    this.load();
    this.frame.addEventListener('load', () => {
      const style = this.page!.createElement('style');
      style.textContent = of.css;
      this.page!.head.append(style);
      // (the page fills itself once its data is read)
      const filled = new MutationObserver(() => {
        if (!this.page || !of.isFilled(this.page)) return;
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
      const mounted = () => {
        // (a story's picture is in its element)
        const root = page?.querySelector('mvs-story')?.shadowRoot ?? page;
        const app = [...(root?.querySelectorAll<Shown>('*') ?? [])].find((e) => e.molstar)?.molstar?.app;
        return app && Promise.resolve(app.ready);
      };
      let ready: Promise<unknown> | undefined;
      while (page && page === this.page) {
        ready = this.of.isFilled(page) ? (this.of.drawn ? this.of.drawn(page, this.state) : mounted()) : undefined;
        if (ready) break;
        await wait(16);
      }
      await ready;
      // (its first frames, by the page's own clock)
      const frame = () => new Promise((r) => page?.defaultView?.requestAnimationFrame(r));
      await frame();
      await frame();
    };
    await Promise.race([drawn().catch(() => {}), wait(20_000)]);
    if (page === this.page) this.frame.dataset.shown = '';
  }

  private load() {
    const { address } = this.of;
    const next = typeof address === 'string' ? address : address(this.state);
    if (next === this.address) return;
    this.address = next;
    delete this.frame.dataset.shown;
    this.frame.src = next;
  }

  private get page() {
    return this.frame.contentDocument;
  }

  show(state: S, isWide: boolean) {
    this.state = state;
    this.isWide = isWide;
    this.load();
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
    if (this.page && this.of.isFilled(this.page)) this.of.apply(this.page, this.state);
  }
}

export function PageWindow(props: { page: Pick<PackedPage, 'frame' | 'fit'> }): Child {
  const box = (<div class="gt-window">{props.page.frame}</div>) as HTMLElement;
  const sized = new ResizeObserver(() => props.page.fit());
  sized.observe(box);
  onCleanup(() => sized.disconnect());
  return box;
}

export interface PageSlide<S> extends SlideOf<PackedPage<S>> {
  readonly app?: S;
}

/** A guide whose app is the packed page; a slide without a state of it leaves it as it was. */
export function PackedGuide<S>(props: { slides: readonly PageSlide<S>[]; page: PageOf<S> }): Child {
  const page = new PackedPage(props.page);
  return (
    <GuideFrame
      slides={props.slides}
      app={page}
      show={(s) => s.app && page.show(s.app, s.layout === 'app')}
      kindOf={(s) => {
        if (s.layout !== 'side' && s.layout !== 'app') return '';
        return (s.app && props.page.kindOf?.(s.app)) ?? 'The app is live, and packed by the command.';
      }}
    >
      <PageWindow page={page} />
    </GuideFrame>
  );
}
