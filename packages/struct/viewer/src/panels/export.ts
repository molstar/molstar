/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Export panel (viewer › Export), its code a chunk.

import { ExportView } from '../views/export/export-view.js';
import type { PanelRecord } from './panel.js';

export const ExportPanel = {
  id: 'core.tab.export',
  label: 'Export',
  icon: 'download',
  view: ExportView,
  region: true,
  places: ['export-section', 'export-output'],
  pieces: ['core.export-section.'],
  sections: {
    image: 'core.export-section.image',
    camera: 'core.export-section.camera',
    session: 'core.export-section.session',
    geometry: 'core.export-section.geometry',
    models: 'core.export-section.models',
  },
  added: 'export-section',
  // with no canvas or no exporter it says why it cannot
  needs: [],
  spec: ['export'],
  shared: [],
  uncomposed: (plugin, alone) =>
    !alone || plugin.commands.get('export.geometry') ? [] : ['core.export-section.geometry'],
} as const satisfies PanelRecord;
