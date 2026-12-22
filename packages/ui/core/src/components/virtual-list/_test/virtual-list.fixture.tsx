/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `virtual-list.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a virtual list with a
// selection in a short box. `window.virtualList` measures the focused row's ring.

import '../../../styles/base.js';
import { focusRing, nextFrame } from '../../../_test/focus-ring.js';
import { render } from '../../../dom/index.js';
import { ListSelection } from '../../../selection/list-selection.js';
import { ViewRow } from '../../../shell/view-frame.js';
import { state } from '../../../state.js';
import { adoptStyles } from '../../../styles/registry.js';
import { VirtualList } from '../virtual-list.js';

const lines = state<readonly string[]>(Array.from({ length: 100 }, (_, i) => `v${i}`));
const picked = state<ReadonlySet<string>>(new Set());
const port = {
  value: picked,
  set: (keys: readonly string[]) => picked.set(new Set(keys)),
  clear: () => picked.set(new Set()),
};
const selection = new ListSelection<string>({ port, rows: () => lines.value });

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () => (
    <div style="display: flex; flex-direction: column; width: 260px; height: 220px; overflow: hidden;">
      <VirtualList items={lines.asReadonly} itemKey={(k) => k} selection={selection} role="listbox" aria-label="Lines">
        {(k) => <ViewRow role="option" tabIndex={-1} label={`Line ${k.slice(1)}`} data-line={k} />}
      </VirtualList>
    </div>
  ),
  container,
);

declare global {
  interface Window {
    virtualList: typeof virtualList;
  }
}

const virtualList = {
  frame: nextFrame,
  ring: focusRing,
};
window.virtualList = virtualList;
