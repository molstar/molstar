/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from swatches.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'colorButton': 'msui-swatches-colorButton',
  'colorTile': 'msui-swatches-colorTile',
  'picker': 'msui-swatches-picker',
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
  grid-template-columns: repeat(var(--msui-swatches-columns, auto-fill), minmax(var(--msui-row), var(--msui-header)));
  justify-content: start;
  gap: var(--msui-space-2);
  padding-block: var(--msui-space-1);
  display: grid;
}

.msui-swatches-tile {
  width: 100%;
  min-width: 0;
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

.msui-swatches-picker {
  display: grid;
}

.msui-swatches-colorTile {
  width: var(--msui-icon-size, var(--msui-control-height));
  height: var(--msui-icon-size, var(--msui-control-height));
  border-radius: var(--msui-radius-sm);
  background: none;
  border: 0;
  flex: none;
  place-items: center;
  padding: 0;
  display: inline-grid;

  &:before {
    content: "";
    width: var(--msui-icon-sm);
    height: var(--msui-icon-sm);
    border-radius: var(--msui-radius-sm);
    background: var(--msui-tile-paint, transparent);
    box-shadow: inset 0 0 0 1px color-mix(in oklab, var(--msui-text), transparent 88%);
  }

  &:is(button) {
    cursor: pointer;
  }

  &:focus-visible {
    outline: var(--msui-picked-ring);
    outline-offset: 0;
  }

  &[data-failed]:before {
    box-shadow: 0 0 0 1px var(--msui-danger);
  }

  &:is(button):hover:before {
    box-shadow: 0 0 0 1px var(--msui-text-muted);
  }
}

.msui-swatches-colorButton {
  display: contents;
}
}
`);
