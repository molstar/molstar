/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from segmented.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'content': 'msui-segmented-content',
  'fallback': 'msui-segmented-fallback',
  'segment': 'msui-segmented-segment',
  'segmented': 'msui-segmented-segmented',
  'well': 'msui-segmented-well',
} as const;

defineStyles('components/segmented/segmented.module.css', `@layer msui.components {
.msui-segmented-segmented {
  --msui-segmented-height: var(--msui-row);
  --msui-segmented-pad: var(--msui-surface-pad);
  --msui-segmented-radius: var(--msui-radius-lg);
  --msui-segmented-icon: var(--msui-icon);
  --msui-segmented-row: 1;
  gap: var(--msui-space-1);
  min-width: 0;
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  grid-template-columns: minmax(0, 1fr);
  display: grid;

  &[data-labelled] {
    --msui-segmented-row: 2;
  }

  &[data-narrow] > .msui-segmented-well {
    visibility: hidden;
    max-block-size: 0;
    padding-block: 0;
    overflow: hidden;
  }

  &[data-size="sm"] {
    --msui-segmented-height: var(--msui-control-height);
    --msui-segmented-pad: 2px;
    --msui-segmented-radius: var(--msui-radius-md);
    --msui-segmented-icon: var(--msui-icon-sm);
  }

  &[data-size="lg"] {
    --msui-segmented-height: var(--msui-strip-height);
    --msui-segmented-icon: var(--msui-strip-icon);
  }

  &[data-bare] {
    --msui-segmented-height: max(var(--msui-segmented-bare-height, var(--msui-row)), var(--msui-touch-target, 0px));
    --msui-segmented-pad: 0px;
    --msui-segmented-radius: var(--msui-radius-md);
  }
}

.msui-segmented-segmented[data-narrow-pending] > .msui-segmented-well {
  overflow: hidden;
}

.msui-segmented-well, .msui-segmented-fallback {
  grid-row: var(--msui-segmented-row);
  grid-column: 1;
}

.msui-segmented-fallback {
  min-width: 0;
  display: none;

  & > *, .msui-segmented-segmented[data-narrow] > & {
    display: block;
  }
}

.msui-segmented-well {
  --msui-segmented-min: 64px;
  --msui-segmented-column: max(var(--msui-segmented-height), var(--msui-segmented-min));
  grid-auto-flow: column;
  grid-auto-columns: minmax(var(--msui-segmented-column), 1fr);
  row-gap: var(--msui-space-1);
  padding: var(--msui-segmented-pad);
  border-radius: var(--msui-segmented-radius);
  background: var(--msui-surface-sunken);
  box-shadow: var(--msui-surface-edge);
  display: grid;

  &[data-icons] {
    --msui-segmented-min: var(--msui-segmented-height);
  }

  [data-bare] > & {
    box-shadow: none;
    background: none;
  }
}

.msui-segmented-content {
  align-items: center;
  gap: var(--msui-icon-gap);
  flex: none;
  display: inline-flex;
}

.msui-segmented-segment {
  --msui-icon-size: var(--msui-segmented-icon);
  min-width: 0;
  height: var(--msui-segmented-height);
  padding: 0 var(--msui-control-inset);
  border-radius: max(0px, calc(var(--msui-segmented-radius) - var(--msui-segmented-pad)));
  color: var(--msui-text-muted);
  white-space: nowrap;
  justify-content: center;
  align-items: center;
  display: flex;

  [data-icons] > & {
    padding: 0;
  }

  &:hover:not([aria-disabled="true"]) {
    color: var(--msui-text);
  }

  &[aria-checked="true"] {
    background: var(--msui-surface-raised);
    box-shadow: 0 0 0 1px var(--msui-line),
      inset 0 0 0 1px var(--msui-selected-edge);
    color: var(--msui-accent-strong);
  }

  [data-bare] &:hover:not([aria-disabled="true"], [aria-checked="true"]) {
    background: var(--msui-control-hover);
  }

  [data-bare] &[aria-checked="true"] {
    background: var(--msui-control-active);
    box-shadow: inset 0 0 0 1px var(--msui-selected-edge);
  }

  &[aria-disabled="true"] {
    color: color-mix(in oklab, var(--msui-text-subtle), transparent 50%);
    cursor: default;
  }
}
}
`);
