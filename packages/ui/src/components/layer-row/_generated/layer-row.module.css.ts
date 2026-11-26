/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from layer-row.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'amount': 'msui-layer-row-amount',
  'material': 'msui-layer-row-material',
} as const;

defineStyles('components/layer-row/layer-row.module.css', `@layer msui.components {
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
