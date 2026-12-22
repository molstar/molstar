/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `option-list.browser.ts` builds and loads in Chromium (by hand, `test:browser`): a listbox of many
// (`OptionList` with its search) in a short box. `window.optionList` measures the focused option's ring.

import '../../../styles/base.js';
import { focusRing, nextFrame } from '../../../_test/focus-ring.js';
import { render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { adoptStyles } from '../../../styles/registry.js';
import { OptionList, type SelectOption } from '../select.js';

const options: SelectOption[] = Array.from({ length: 14 }, (_, i) => [`o${i}`, `Option ${i}`]);
const picked = state<ReadonlySet<string>>(new Set());
const port = {
  value: picked,
  set: (keys: readonly string[]) => picked.set(new Set(keys)),
  clear: () => picked.set(new Set()),
};

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () => (
    <div style="display: flex; flex-direction: column; width: 260px; height: 220px; overflow: hidden;">
      <OptionList options={options} selection={port} onClose={() => {}} aria-label="Options" />
    </div>
  ),
  container,
);

declare global {
  interface Window {
    optionList: typeof optionList;
  }
}

const optionList = {
  frame: nextFrame,
  ring: focusRing,
};
window.optionList = optionList;
