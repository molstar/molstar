/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from reorder.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'grip': 'msui-reorder-grip',
  'live': 'msui-reorder-live',
} as const;

defineStyles('components/reorder/reorder.module.css', `@layer msui.components {
.msui-reorder-grip {
  width: var(--msui-icon-slot);
  height: var(--msui-control-height);
  border-radius: var(--msui-radius-sm);
  color: var(--msui-text-muted);
  cursor: grab;
  touch-action: none;
  background: none;
  border: 0;
  flex: none;
  justify-content: center;
  align-items: center;
  padding: 0;
  display: inline-flex;

  &:focus-visible {
    outline: var(--msui-picked-ring);
    outline-offset: var(--msui-picked-offset);
  }
}

.msui-reorder-live {
  clip-path: inset(50%);
  white-space: nowrap;
  width: 1px;
  height: 1px;
  position: absolute;
  overflow: hidden;
}
}
`);
