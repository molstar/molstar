/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from zoom.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'controls': 'msui-zoom-controls',
  'svg': 'msui-zoom-svg',
  'zoom': 'msui-zoom-zoom',
} as const;

defineStyles('components/zoom/zoom.module.css', `@layer msui.components {
.msui-zoom-zoom {
  flex: 1 1 0;
  min-width: 0;
  min-height: 0;
  display: flex;
  position: relative;
  overflow: hidden;

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-zoom-svg {
  touch-action: none;
  user-select: none;
  flex: auto;
  width: 100%;
  height: 100%;
  display: block;
}

.msui-zoom-controls {
  right: var(--msui-space-2);
  bottom: var(--msui-space-2);
  padding: var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
  display: flex;
  position: absolute;
}
}
`);
