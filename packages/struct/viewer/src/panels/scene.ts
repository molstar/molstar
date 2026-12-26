/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene panel (viewer › Scene) and its lower half in an element of its own, their code a chunk (the viewer has it in
// its start).

import { lazyView } from '@molstar/ui/shell/view-host';
import { UnitCellRow } from '../views/scene/scene-unit-cell.js';
import type { PanelRecord } from './panel.js';

export const ScenePanel = {
  id: 'core.tab.scene',
  label: 'Scene',
  // a thing in 3D: what is loaded and shown (Snapshots took the stack, the author: "maybe use the icon we have for
  // scene for snapshots and pick new one for scene?")
  icon: 'box',
  view: lazyView(() => import('../views/scene/scene-view.js').then((m) => m.SceneView), { what: 'The Scene panel' }),
  fill: true,
  region: true,
  places: ['node-menu', 'scene-row-part', 'scene-other-row', 'inspector-section', 'editor'],
  parts: [UnitCellRow],
  pieces: [
    'core.node.',
    'core.scene.',
    'core.scene-toolbar.',
    'core.place.',
    'core.focus.',
    'core.density.',
    'core.sequence.',
    'core.inspector.',
  ],
  sections: {
    'state-tree': 'core.scene-toolbar.state-tree',
    animation: 'core.scene-toolbar.animation',
    // the row of the sequence shown
    sequence: undefined,
  },
  added: 'inspector-section',
  needs: [],
  spec: ['busy'],
  shared: ['scene.models', 'scene.state-tree', 'scene.animation', 'scene.editors'],
  uncomposed: ({ commands }) => [
    ...(commands.get('state.get') ? [] : (['core.scene-toolbar.state-tree'] as const)),
    ...(commands.get('trajectory.play') || commands.get('animation.play')
      ? []
      : (['core.scene-toolbar.animation'] as const)),
  ],
} as const satisfies PanelRecord;

/** What is picked in Scene, beside it: the picked row's inspector, a cell's of the State tree, Animation. */
export const SceneInspectorPart = {
  ...ScenePanel,
  id: 'core.scene.inspector',
  label: 'Inspector',
  icon: 'sliders-horizontal',
  view: lazyView(() => import('../views/scene/scene-lower.js').then((m) => m.SceneInspectorView), {
    what: 'The inspector',
  }),
  halfOf: ScenePanel.id,
  sections: {},
  // once, with the rows
  uncomposed: undefined,
} as const satisfies PanelRecord;
