/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `stage-card.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the story's card under the
// line, with a deck, a long text and on a compact stage. `window.stageCard` measures its blocks.

import '../../styles/base.js';
import { blocksIn, type DrawnBlock } from '../../_test/blocks.js';
import { render } from '../../dom/index.js';
import { adoptStyles } from '../../styles/registry.js';
import { StageCardDemo, type StageCardDemoProps } from '../_stories/stage-card.js';

const Cases: Record<string, StageCardDemoProps> = {
  playing: { deck: true, playing: true, idleMs: 800 },
  plain: {},
  deck: { deck: true },
  long: { deck: true, long: true, height: 300 },
  compact: { width: 420, deck: true, long: true },
};

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () =>
    Object.entries(Cases).map(([id, c]) => (
      <div id={id}>
        <StageCardDemo {...c} />
      </div>
    )) as never,
  container,
);

const stageCard = {
  async ready(): Promise<void> {
    for (let i = 0; i < 6; i++) await new Promise((done) => requestAnimationFrame(done));
  },
  blocks(id: string): DrawnBlock[] {
    const root = document.querySelector<HTMLElement>(`#${id} [data-line-stage]`)!;
    return blocksIn(root, (el) =>
      el.hasAttribute('data-stage-card')
        ? 'card'
        : el.hasAttribute('data-stage-block')
          ? 'deck'
          : el.closest('[data-line-segment]')
            ? 'line'
            : el.closest('[role="toolbar"]')
              ? 'corner'
              : undefined,
    );
  },
};
export type StageCardPage = typeof stageCard;
(window as unknown as { stageCard: StageCardPage }).stageCard = stageCard;
