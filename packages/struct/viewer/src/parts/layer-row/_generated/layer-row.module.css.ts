/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from layer-row.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '@molstar/ui/styles/registry';

export const classes = {
  'amount': 'msui-struct-layer-row-amount',
  'material': 'msui-struct-layer-row-material',
} as const;

defineStyles('struct/parts/layer-row/layer-row.module.css', `@layer msui.components {
.msui-struct-layer-row-amount {
  width: calc(24 * var(--msui-unit));
  align-items: center;
  min-width: 0;
  display: inline-flex;
}

.msui-struct-layer-row-amount > input {
  width: 100%;
  margin: 0;
}

.msui-struct-layer-row-material {
  padding-inline: var(--msui-inner);
  display: grid;
}
}
`);
