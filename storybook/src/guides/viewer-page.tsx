/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page of `examples/struct-practical`, made by its own `start` in the guide itself: no copy, nothing packed.

import { type Child, onCleanup } from '@molstar/ui/dom';
import html from '@molstar/struct-practical-example/src/index.html?raw';
import lysozyme from '../../../data/examples/1hew.bcif?url&no-inline';
import p53 from '../../../data/examples/1tup.bcif?url&no-inline';
import hemoglobin from '../../../data/examples/2dn1.bcif?url&no-inline';
import { GuideFrame, type SlideOf } from './guide-frame.js';

const Files: Readonly<Record<string, string>> = { '1hew': lysozyme, '2dn1': hemoglobin, '1tup': p53 };

export interface ViewerSlide extends SlideOf<ViewerPage> {
  /** The question that the page is at (from 0), and whether its answer is shown; absent: as it was left. */
  readonly task?: number;
  readonly answered?: boolean;
  /** The viewer's panel: a tab open, or only the tabs. */
  readonly tab?: 'export' | 'selection';
}

/** The page fills its place here; beside the words of a slide its own questions are left out. */
const Fit = `
.own-page, .own-page .page { height: 100%; }
.gt-side .own-page :is(.head, .side), .gt-cover .own-page :is(.head, .side) { display: none; }
.gt-side .own-page .sheet, .gt-cover .own-page .sheet { height: 100%; grid-template: 'viewer' minmax(0, 1fr) / minmax(0, 1fr); }
@media (max-width: 820px) { .gt-app:has(.own-page) .page { height: 100%; } }
`;

export class ViewerPage {
  private readonly made: ReturnType<ViewerPage['start']>;
  private wish: Pick<ViewerSlide, 'task' | 'answered' | 'tab'> = {};

  constructor(readonly element: HTMLElement) {
    const page = new DOMParser().parseFromString(html, 'text/html');
    const style = document.createElement('style');
    style.textContent = page.querySelector('style')!.textContent + Fit;
    element.replaceChildren(style, page.querySelector('.page')!);
    this.made = this.start();
  }

  private async start() {
    // (the slides are there before Mol* is)
    const { start } = await import('@molstar/struct-practical-example/start');
    // the page finds its places by id: they are in the document by now
    const [made] = await start((entry) => Files[entry]);
    this.element.dataset.shown = '';
    this.press();
    void this.panel(made);
    return made;
  }

  /** What a slide speaks of, by the page's own buttons and the viewer's own methods. */
  show(wish: Pick<ViewerSlide, 'task' | 'answered' | 'tab'>) {
    this.wish = wish;
    this.press();
    void this.made.then((made) => this.panel(made));
  }

  private press() {
    const { task, answered } = this.wish;
    if (task === undefined) return;
    this.element.querySelectorAll<HTMLButtonElement>('#tasks button')[task]?.click();
    const show = this.element.querySelector<HTMLButtonElement>('#show');
    if (answered && show && !show.hidden) show.click();
  }

  private async panel({ viewer }: Awaited<ReturnType<ViewerPage['start']>>) {
    if (this.wish.tab) await viewer.show(this.wish.tab);
    else await viewer.setPanel({ panel: 'collapsed' });
  }

  async dispose() {
    await (await this.made).dispose();
  }
}

/** The guide: its slides beside the page of the practical. */
export function ViewerGuideView(props: { slides: readonly ViewerSlide[] }): Child {
  const element = document.createElement('div');
  element.className = 'own-page';
  const page = new ViewerPage(element);
  onCleanup(() => void page.dispose());
  return (
    <GuideFrame
      slides={props.slides}
      app={page}
      show={({ task, answered, tab }) => page.show({ task, answered, tab })}
      kindOf={(s) =>
        s.layout === 'side' || s.layout === 'app' ? 'The viewer is live, and the code is its page’s.' : ''
      }
    >
      <div class="gt-window">{element}</div>
    </GuideFrame>
  );
}
