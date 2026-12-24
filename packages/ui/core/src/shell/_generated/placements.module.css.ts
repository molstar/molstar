/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from placements.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'inPlace': 'msui-shell-placements-inPlace',
  'surface': 'msui-shell-placements-surface',
} as const;

defineStyles('shell/placements.module.css', `@layer msui.components {
.msui-shell-placements-surface {
  width: var(--msui-card-w, 100%);
  height: var(--msui-card-h, 100%);
  flex-direction: column;
  display: flex;
  overflow: hidden;
}

.msui-shell-placements-inPlace {
  left: var(--msui-over-x, 0px);
  top: var(--msui-over-y, 0px);
  width: var(--msui-over-w, 100%);
  height: var(--msui-over-h, 100%);
  z-index: 0;
  background: var(--msui-stage-color, var(--msui-surface));
  pointer-events: auto;
  flex-direction: column;
  min-width: 0;
  min-height: 0;
  display: flex;
  position: absolute;
}
}
`);
