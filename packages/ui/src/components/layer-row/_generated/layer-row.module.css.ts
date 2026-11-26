/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from layer-row.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'amount': 'msui-layer-row-amount',
  'grip': 'msui-layer-row-grip',
  'material': 'msui-layer-row-material',
} as const;

defineStyles('components/layer-row/layer-row.module.css', `@layer msui.components {
.msui-layer-row-grip {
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

.msui-layer-row-amount {
  width: calc(24 * var(--msui-unit));
  align-items: center;
  min-width: 0;
  display: inline-flex;
}

.msui-layer-row-amount > input {
  width: 100%;
  margin: 0;
}

.msui-layer-row-material {
  padding-inline: var(--msui-inner);
  display: grid;
}
}
`);
