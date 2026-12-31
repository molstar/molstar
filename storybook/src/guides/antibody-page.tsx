/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page of `examples/antibody-formats`, made by its own `start` in the guide itself: no copy, nothing packed.

import { type Child, onCleanup } from '@molstar/ui/dom';
import html from '@molstar/antibody-formats-example/src/index.html?raw';
import fv from '../../../data/examples/antibody/1fvc.bcif?url&no-inline';
import fab from '../../../data/examples/antibody/1n8z.bcif?url&no-inline';
import scfv from '../../../data/examples/antibody/6zqk.bcif?url&no-inline';
import diabody from '../../../data/examples/antibody/7kbp.bcif?url&no-inline';
import masked from '../../../data/examples/antibody/7pkl.bcif?url&no-inline';
import bispecific from '../../../data/examples/antibody/8ffj.bcif?url&no-inline';
import formats from '../../../data/examples/antibody/formats.json?url&no-inline';
import { GuideFrame, type SlideOf } from './guide-frame.js';

const Files: Readonly<Record<string, string>> = {
  'formats.json': formats,
  '1fvc.bcif': fv,
  '1n8z.bcif': fab,
  '6zqk.bcif': scfv,
  '7kbp.bcif': diabody,
  '7pkl.bcif': masked,
  '8ffj.bcif': bispecific,
};

export interface AntibodySlide extends SlideOf<AntibodyPage> {
  /** The format shown, by the name on its button; absent: as it was left. */
  readonly format?: string;
  /** What of the page the slide is about: the rest makes room for it. */
  readonly part?: 'drawing' | 'letters';
}

/** The page fills its place here; beside the words of a slide, only what they are about. */
const Fit = `
.own-page, .own-page .page { height: 100%; }
.gt-side .own-page .head, .gt-whole .own-page .head, .gt-cover .own-page :is(.head, .format, .letters) { display: none; }
.gt-side .own-page[data-part='drawing'] .letters, .gt-side .own-page[data-part='letters'] .format { display: none; }
@media (min-width: 821px) {
  .gt-cover .own-page .sheet { grid-template: 'formats' 104px 'molecule' minmax(0, 1fr) / minmax(0, 1fr); }
  .gt-side .own-page[data-part='drawing'] .sheet { grid-template: 'formats formats' 104px 'format molecule' minmax(0, 1fr) / 264px minmax(0, 1fr); }
  .gt-side .own-page[data-part='letters'] .sheet { grid-template: 'formats' 104px 'molecule' minmax(0, 1fr) 'letters' auto / minmax(0, 1fr); }
}
@media (min-width: 1100px) {
  .gt-whole .own-page .sheet { grid-template: 'formats format molecule' minmax(0, 1fr) 'letters letters letters' auto / 124px 480px minmax(0, 1fr); }
  .gt-whole .own-page .format { flex-direction: row; align-items: center; }
  .gt-whole .own-page #drawing { flex: 0 0 200px; height: 100%; } .gt-whole .own-page #drawing svg { --unit: 1.7px; }
  .gt-whole .own-page #formats button { padding: 2px 4px; gap: 1px; }
}
@media (min-width: 821px) { .gt-cover .gt-app:has(.own-page) { left: 40%; padding: 4vh 2.5vw 4vh 0; } .gt-cover:has(.own-page) .gt-slide { right: 60%; } }
.gt-cover:has(.own-page) .gt-slide h2 { font-size: clamp(34px, 4.4vw, 80px); }
.gt-cover .gt-window:has(.own-page) { border: 1px solid var(--line); border-radius: 12px; }
@media (max-width: 820px) { .gt-app:has(.own-page) { height: auto !important; } .own-page, .own-page .page, .gt-window:has(.own-page) { height: auto; } }
`;

export class AntibodyPage {
  private readonly made: ReturnType<AntibodyPage['start']>;
  private format?: string;

  constructor(readonly element: HTMLElement) {
    const page = new DOMParser().parseFromString(html, 'text/html');
    const style = document.createElement('style');
    style.textContent = page.querySelector('style')!.textContent + Fit;
    element.replaceChildren(style, page.querySelector('.page')!);
    this.made = this.start();
  }

  private async start() {
    // (the slides are there before Mol* is)
    const { start } = await import('@molstar/antibody-formats-example/start');
    // the page finds its places by id: they are in the document by now
    const [made] = await start((name) => Files[name]);
    this.element.dataset.shown = '';
    this.press();
    return made;
  }

  /** The format a slide speaks of, pressed as a reader would. */
  show({ format, part }: Pick<AntibodySlide, 'format' | 'part'>) {
    this.format = format;
    this.element.dataset.part = part ?? '';
    this.press();
    // another place on the slide: framed again once it is laid out
    void this.made.then(({ reset }) => requestAnimationFrame(() => setTimeout(() => void reset(), 150)));
  }

  private press() {
    const buttons = [...this.element.querySelectorAll<HTMLButtonElement>('#formats button')];
    buttons.find((b) => b.textContent === this.format && b.getAttribute('aria-pressed') !== 'true')?.click();
  }

  async dispose() {
    await (await this.made).dispose();
  }
}

/** The guide: its slides beside the page, which has the format chosen that a slide speaks of. */
export function AntibodyView(props: { slides: readonly AntibodySlide[] }): Child {
  const element = document.createElement('div');
  element.className = 'own-page';
  const page = new AntibodyPage(element);
  onCleanup(() => void page.dispose());
  return (
    <GuideFrame
      slides={props.slides}
      app={page}
      show={(s) => page.show(s)}
      kindOf={(s) => (s.layout === 'side' || s.layout === 'app' ? 'The page is live, and the code is its own.' : '')}
    >
      <div class="gt-window">{element}</div>
    </GuideFrame>
  );
}
