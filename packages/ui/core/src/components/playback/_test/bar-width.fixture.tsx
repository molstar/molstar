/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `bar-width.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the bar with an open scrubber,
// a row in a box of any width, its buttons the row's size or a finger's.

import { State } from '@molstar/core/reactive';
import { announce, render } from '../../../dom/index.js';
import { nextFrame } from '../../../_test/focus-ring.js';
import '../../../styles/base.js';
import { adoptStyles } from '../../../styles/registry.js';
import { ReferenceStory } from '../bar-model.js';
import { PlaybackBar } from '../playback-bar.js';

const story = new ReferenceStory({
  steps: Array.from({ length: 12 }, (_, i) => ({ title: `Scene ${i + 1}`, clip: 2, autoplay: false })),
  index: 10,
});
adoptStyles(document);
document.body.style.margin = '0';
const container = document.createElement('div');
container.className = 'msui-root';
container.style.height = '100vh';
document.body.append(container);
const size = new State<'sm' | 'lg'>('sm');
let box!: HTMLElement;
render(
  () => (
    <div ref={(el: HTMLElement) => (box = el)}>
      <PlaybackBar
        sequence={story.sequence}
        clip={story.clip}
        foldable
        expanded={new State(true)}
        variant="inline"
        size={size}
      />
    </div>
  ),
  container,
);

const barWidth = {
  frame: nextFrame,
  /** Px the bar's parts go past its end, and what of it shows. */
  at(width: number, of: 'sm' | 'lg'): { over: number; hasTime: boolean; hasPosition: boolean; button: number } {
    size.set(of);
    box.style.width = `${width}px`;
    const bar = box.querySelector('section')!;
    const end = bar.getBoundingClientRect().right;
    const parts = [...bar.querySelectorAll('button, input, span')].map((e) => e.getBoundingClientRect());
    const time = [...bar.querySelectorAll('span')].filter((s) => / \/ .* s$/.test(s.textContent ?? '')).at(-1);
    return {
      over: Math.max(0, ...parts.map((r) => r.right - end)),
      hasTime: !!time?.offsetWidth,
      hasPosition: !!bar.querySelector<HTMLElement>('[data-position-list], [role=status]')?.offsetWidth,
      button: bar.querySelector('button')!.offsetHeight,
    };
  },
  /** Px a page one screen high scrolls once something was announced. */
  async scrolls(): Promise<number> {
    announce('Step 2');
    await nextFrame();
    await nextFrame();
    const { scrollHeight, clientHeight } = document.documentElement;
    return scrollHeight - clientHeight;
  },
};
declare global {
  interface Window {
    barWidth: typeof barWidth;
  }
}
window.barWidth = barWidth;
