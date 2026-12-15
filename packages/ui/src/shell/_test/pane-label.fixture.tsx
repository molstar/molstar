/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `pane-label.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the story's four panes, a
// label each. `window.paneLabels` measures their blocks.

import '../../styles/base.js';
import { blocksIn, type DrawnBlock } from '../../_test/blocks.js';
import { render } from '../../dom/index.js';
import { adoptStyles } from '../../styles/registry.js';
import { DemoShell } from '../_stories/demo.js';

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () => (
    <DemoShell
      options={{
        width: '1100px',
        height: '760px',
        paneLabels: true,
        setup: (s) => {
          s.show('stage', { key: 'b' });
          s.show('stage', { key: 'c' });
          s.show('stage', { key: 'd' });
          s.arrangeGrid();
        },
      }}
    />
  ),
  container,
);

const paneLabels = {
  async ready(): Promise<void> {
    for (let i = 0; i < 6; i++) await new Promise((done) => requestAnimationFrame(done));
  },
  /** Each pane shown: its box, and the blocks over its stage. */
  panes(): { box: { left: number; top: number; width: number; height: number }; blocks: DrawnBlock[] }[] {
    return [...document.querySelectorAll<HTMLElement>('[data-msui-stage]')]
      .filter((s) => s.getBoundingClientRect().width > 0)
      .map((s) => {
        const r = s.getBoundingClientRect();
        return {
          box: { left: r.left, top: r.top, width: r.width, height: r.height },
          blocks: blocksIn(s, (el) =>
            el.hasAttribute('data-stage-block') ? 'label' : el.closest('[role="toolbar"]') ? 'toolbar' : undefined,
          ),
        };
      });
  },
};
export type PaneLabelsPage = typeof paneLabels;
(window as unknown as { paneLabels: PaneLabelsPage }).paneLabels = paneLabels;
