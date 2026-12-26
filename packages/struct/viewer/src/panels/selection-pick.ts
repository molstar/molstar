/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What picks beside the Selection panel in a page (viewer › Selection › In a page): the mode of a click and the text of a
// selection, at the panel's top or in elements of their own; the selection's bar. In a viewer they are the stage's.

import { lazyView } from '@molstar/ui/shell/view-host';
import type { PanelRecord } from './panel.js';
import { SelectionPanel } from './selection.js';

const picks = () => import('../views/selection/pick-view.js');
const { needs } = SelectionPanel;

export const SelectionModePart = {
  id: 'core.selection.mode',
  label: 'What a click does',
  icon: 'mouse-pointer-click',
  view: lazyView(() => picks().then((m) => m.ModeView), { what: 'The click’s mode' }),
  region: false,
  halfOf: SelectionPanel.id,
  places: [],
  pieces: [],
  sections: {},
  needs,
  spec: [],
  shared: [],
} as const satisfies PanelRecord;

export const SelectionFieldPart = {
  ...SelectionModePart,
  id: 'core.selection.field',
  label: 'Select by text',
  icon: 'text-cursor-input',
  view: lazyView(() => picks().then((m) => m.TextView), { what: 'The selection’s field' }),
  shared: ['selection.text'],
} as const satisfies PanelRecord;

export const SelectionBarPart = {
  id: 'core.frame.selection-bar',
  label: 'Selection bar',
  icon: 'mouse-pointer-click',
  view: lazyView(() => import('../views/selection/selection-bar-alone.js').then((m) => m.SelectionBarAlone), {
    what: 'The selection’s bar',
  }),
  region: false,
  places: [],
  pieces: ['core.selection.'],
  sections: {},
  needs,
  spec: [],
  shared: ['selection.bar'],
} as const satisfies PanelRecord;
