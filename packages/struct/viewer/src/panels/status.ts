/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The line of the answers in an element of its own (viewer › Hosts › Panels alone, Answers).

import type { PanelRecord } from './panel.js';

export const StatusPart = {
  id: 'core.frame.status',
  label: 'Status',
  icon: 'info',
  region: false,
  places: [],
  pieces: [],
  sections: {},
  needs: [],
  spec: [],
  shared: [],
} as const satisfies PanelRecord;
