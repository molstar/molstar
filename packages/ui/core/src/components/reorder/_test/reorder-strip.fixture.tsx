/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `reorder-strip.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the story's strip, and a
// tall list of whole-row handles in a box that scrolls.

import '../../../styles/base.js';
import { State } from '@molstar/core/reactive';
import { For, render } from '../../../dom/index.js';
import { adoptStyles } from '../../../styles/registry.js';
import { StripDemo } from '../_stories/strip.js';
import { reorderRows } from '../drag-to-reorder.js';

function TallList() {
  const rows = new State<readonly string[]>(Array.from({ length: 30 }, (_, i) => `r${i}`));
  return (
    <div id="tall-scroll" style="height: 200px; width: 240px; overflow-y: auto;">
      <div
        id="tall"
        ref={(el: HTMLElement) =>
          reorderRows(el, '[data-id]', (id, to) => {
            const rest = rows.value.filter((r) => r !== id);
            rest.splice(to, 0, id);
            rows.set(rest);
          })
        }
      >
        <For each={rows} by={(r) => r}>
          {(r) => (
            <div class="msui-row msui-row-plain" data-id={r} tabIndex={0}>
              {r}
            </div>
          )}
        </For>
      </div>
    </div>
  );
}

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () => (
    <div style="padding: 24px; display: grid; gap: 24px;">
      <div id="strip">
        <StripDemo />
      </div>
      <TallList />
    </div>
  ),
  container,
);
