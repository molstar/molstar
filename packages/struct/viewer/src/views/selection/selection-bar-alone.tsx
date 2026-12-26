/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's bar in an element of a page (viewer › Selection › In a page): the stage's, with no stage.

import { domView } from '@molstar/ui/dom';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { PanelContext } from '../../panels/panel.js';
import { SelectionBarModel } from './selection-bar.js';
import { BarSlot } from './selection-bar-view.js';
import { aloneMenuHost } from './viewer-menus.js';

// centered in its element; in an element over a picture that lets presses through, so does this beside the bar
defineStyles(
  'struct-viewer/selection-bar-alone',
  `@layer msui.components {
  [data-struct-panel]:has([data-bar-alone]) {
    pointer-events: none;
  }
  [data-bar-alone] {
    display: flex;
    justify-content: center;
    min-width: 0;
  }
  [data-bar-alone] > * {
    min-width: 0;
    max-width: 100%;
    pointer-events: auto;
  }
}`,
);

export const SelectionBarAlone = domView<PanelContext>(({ ctx }) => {
  const { plugin, viewer } = ctx;
  // the host's: what a clear left to restore outlives the element
  const model = viewer.shared.of(
    'selection.bar',
    () => new SelectionBarModel({ ...aloneMenuHost(plugin), pieces: viewer.places.pieces }),
  );
  return (
    <div data-bar-alone="">
      <BarSlot model={model} source={plugin.commands} canvas={() => undefined} />
    </div>
  );
});
