/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Selection panel (viewer › Selection), its code a chunk.

import { SelectionTabView } from '../views/selection/selection-tab.js';
import type { PanelRecord } from './panel.js';

/** What each section is nothing without: its command. */
const Runs = {
  color: 'representation.color',
  'show-as': 'representation.set',
  measure: 'measurement.add',
  clipping: 'clipping.add',
  move: 'move.set',
  superpose: 'superposition.by-chains',
} as const;

export const SelectionPanel = {
  id: 'core.tab.selection',
  label: 'Selection',
  icon: 'mouse-pointer-click',
  view: SelectionTabView,
  region: true,
  places: ['selection-section'],
  pieces: ['core.selection-section.'],
  sections: {
    color: 'core.selection-section.color',
    'show-as': 'core.selection-section.show-as',
    measure: 'core.selection-section.measure',
    clipping: 'core.selection-section.clipping',
    move: 'core.selection-section.move',
    superpose: 'core.selection-section.superpose',
  },
  added: 'selection-section',
  needs: [{ feature: 'Selection', there: (plugin) => 'selection' in plugin.models }],
  spec: ['selection'],
  shared: ['selection.open'],
  uncomposed: (plugin) =>
    Object.entries(Runs).flatMap(([name, id]) =>
      plugin.commands.get(id) ? [] : [`core.selection-section.${name as keyof typeof Runs}` as const],
    ),
} as const satisfies PanelRecord;
