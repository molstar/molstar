/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page `bindings-view.browser.ts` builds and loads in Chromium (by hand, `test:browser`): the list of keys and
// gestures at several widths, in both directions of text, and right to left a key everywhere else one is shown: a tip,
// a toolbar's caption, a menu's row.

import '../../styles/base.js';
import { createRoot, render } from '../../dom/index.js';
import { openMenu } from '../../components/context-menu/context-menu.js';
import { Toolbar } from '../../components/toolbar/toolbar.js';
import { installTooltips } from '../../components/tooltip/tooltip.js';
import { adoptStyles } from '../../styles/registry.js';
import { BindingGroups } from '../bindings-view.js';
import type { InputBindingGroup } from '../keys-model.js';

const groups: InputBindingGroup[] = [
  {
    title: 'Move',
    bindings: [
      {
        action: 'Pan',
        input: ['Drag'],
        on: 'on an axis, a ruler, an empty space',
        or: [{ input: ['Shift', 'Wheel'] }, { input: ['Space', 'Drag'], on: 'on data, an item' }, { input: ['←'] }],
      },
      { action: 'Extend the superposition', input: ['Shift', 'Click'], on: 'on data, an item, a header' },
      { action: 'Zoom in', input: ['='], or: [{ input: ['+'] }, { input: ['⌘', 'Wheel'] }, { input: ['Pinch'] }] },
      { action: 'Next', input: ['→'] },
    ],
  },
];

adoptStyles(document);
const container = document.createElement('div');
container.className = 'msui-root';
document.body.append(container);
render(
  () =>
    ['ltr', 'rtl'].flatMap((dir) =>
      [180, 220, 280, 340].map((width) => (
        <div id={`${dir}-${width}`} dir={dir as 'ltr'} class="msui-surface" style={`width: ${width}px; margin: 8px;`}>
          <BindingGroups groups={groups} />
        </div>
      )),
    ) as never,
  container,
);

const keys = document.createElement('div');
keys.id = 'keys-rtl';
keys.dir = 'rtl';
container.append(keys);
createRoot(() => installTooltips(keys));
render(
  () => (
    <>
      <button
        type="button"
        id="tipped"
        data-tip="הקודם (⌥←)"
        onClick={(e: MouseEvent) =>
          openMenu(
            { below: e.currentTarget as HTMLElement },
            [
              { id: 'back', label: 'הקודם', keys: 'alt+←', run: () => {} },
              { id: 'all', label: 'הכול', keys: 'mod+shift+alt+A', run: () => {} },
            ],
            { root: keys },
          )
        }
      >
        x
      </button>
      <Toolbar label="Keys" groups={[{ id: 'k', items: [{ id: 'b', label: 'Menu', caption: '⌥←' }] }]} />
    </>
  ),
  keys,
);
