/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from swatches.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'strip': 'msui-swatches-strip',
  'swatches': 'msui-swatches-swatches',
  'tile': 'msui-swatches-tile',
} as const;

defineStyles('components/swatches/swatches.module.css', `@layer msui.components {
.msui-swatches-swatches {
  grid-template-columns: minmax(0, 1fr);
  min-width: 0;
  display: grid;
}

.msui-swatches-strip {
  gap: var(--msui-space-2);
  padding-block: var(--msui-space-1);
  flex-wrap: wrap;
  display: flex;
}

.msui-swatches-tile {
  width: var(--msui-header);
  height: var(--msui-row);
  border-radius: var(--msui-radius-md);
  box-shadow: inset 0 0 0 1px color-mix(in oklab, var(--msui-text), transparent 88%);
  cursor: pointer;
  transition: outline-color var(--msui-motion-fast) var(--msui-ease);
  border: 0;
  flex: none;
  padding: 0;

  &[aria-checked="true"], &:focus-visible {
    outline: var(--msui-picked-ring);
    outline-offset: var(--msui-picked-offset);
  }

  &[aria-disabled="true"] {
    opacity: .4;
    cursor: default;
  }
}
}
`);
