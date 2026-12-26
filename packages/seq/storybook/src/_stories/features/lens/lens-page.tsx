/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { LensPicture } from '@molstar/seq-core/render';
import { createLenses, type LensValueOptions } from '@molstar/seq-viewer/lens';
import { lensIn, lensPopover } from '@molstar/seq-viewer/lens-places';
import { createSeqViewer } from '@molstar/seq-viewer/viewer';
import { DefaultSeqViewerSpec } from '@molstar/seq-viewer/default-spec';
import { State } from '@molstar/core/reactive';
import { SwitchRow } from '@molstar/ui/components/view/switch-row';
import { defineElements, onCleanup } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { chain, ChainSection, chainSpec } from './chain.js';
import { bandSpec } from './compose.js';

// The lens stories' pages: a band with a lens an application placed, and a strip the page draws itself, where the small
// viewer is one like any other. No package of the structure module is imported: a lens is Seq*'s.

export interface LensStory {
  readonly hint: string;
  readonly residues: number;
  readonly place: 'pointer' | 'page';
  readonly values?: LensValueOptions;
  readonly picture?: LensPicture;
  /** The page draws the overview itself. */
  readonly ownStrip?: boolean;
  /** The chain has its author's numbers too, and the page a switch for what the rulers count by. */
  readonly author?: boolean;
}

const Page =
  'display: grid; gap: var(--msui-space-3); padding: var(--msui-space-5); min-height: 100vh; box-sizing: border-box; align-content: start; background: var(--msui-bg); color: var(--msui-text); font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);';
const Around =
  'display: grid; place-items: center; height: 200px; border-radius: var(--msui-radius-lg); background: var(--msui-surface); color: var(--msui-text-muted);';

class LensPage extends UiElement<LensStory> {
  static readonly tag = 'seq-lens-page';

  protected render(story: LensStory): HTMLElement {
    const band = (<div style="min-width: 0;" />) as HTMLElement;
    const under = (<div style="min-width: 0;" />) as HTMLElement;
    const author = new State(story.author === true);
    const root = (
      <div style={Page}>
        <p style="margin: 0; max-width: 80ch; color: var(--msui-text-muted);">{story.hint}</p>
        <div style={Around}>The application’s own content</div>
        {story.author ? <SwitchRow label="The author’s numbers" on={author} onChange={(on) => author.set(on)} /> : null}
        {band}
        {story.place === 'page' ? under : null}
        <div style={Around}>The application’s own content</div>
      </div>
    ) as HTMLElement;
    const c = chain(story.residues);
    if (story.ownStrip) return this._ownStrip(root, band, under, c);
    const viewer = createSeqViewer(bandSpec(story.picture), band);
    const lenses = createLenses(viewer, {
      place: story.place === 'page' ? lensIn(under) : lensPopover(),
      ...(story.values ? { values: story.values } : {}),
    });
    const number = () => viewer.setRulerNumbering(author.value ? 'author' : undefined);
    number();
    onCleanup(author.listen(number));
    onCleanup(() => {
      lenses.dispose();
      viewer.retire();
    });
    void viewer.load(chainSpec(c, story.author));
    return root;
  }

  /** The page's own bars over its own data, and a viewer it moves: no lens, no overview of Seq*'s. */
  private _ownStrip(
    root: HTMLElement,
    band: HTMLElement,
    under: HTMLElement,
    c: ReturnType<typeof chain>,
  ): HTMLElement {
    const n = c.values.length;
    const strip = (
      <svg viewBox={`0 0 ${n} 1`} preserveAspectRatio="none" style="display: block; width: 100%; height: 40px;">
        <path
          d={Array.from(c.values, (v, i) => `M${i} 1V${1 - v}H${i + 1}V1`).join('')}
          style="fill: var(--msui-text-muted);"
        />
      </svg>
    ) as Element;
    band.append(strip);
    const viewer = createSeqViewer(DefaultSeqViewerSpec(), under);
    onCleanup(() => viewer.retire());
    const Window = 40;
    const show = (at: number) => {
      const start = Math.max(0, Math.min(n - Window, at - Window / 2));
      viewer.view.setRange(ChainSection, start, start + Window);
    };
    band.addEventListener('pointermove', (e) => {
      const r = band.getBoundingClientRect();
      show(Math.floor(((e.clientX - r.left) / r.width) * n));
    });
    void viewer.load(chainSpec(c)).then(() => show(0));
    return root;
  }
}

defineElements([LensPage]);

/** A Storybook `render` result: a page with a lens. */
export function lensStory(story: LensStory): HTMLElement {
  const el = document.createElement(LensPage.tag) as LensPage;
  el.model = story;
  return el;
}
