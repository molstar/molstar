/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from item-line.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'block': 'msui-item-line-block',
  'buttons': 'msui-item-line-buttons',
  'item': 'msui-item-line-item',
  'line': 'msui-item-line-line',
} as const;

defineStyles('components/item-line/item-line.module.css', `@layer msui.components {
.msui-item-line-line {
  align-items: stretch;
  gap: var(--msui-space-2);
  pointer-events: none;
  flex: auto;
  min-width: 0;
  height: 100%;
  display: flex;
  overflow: visible;
}

.msui-item-line-block {
  gap: var(--msui-space-1);
  min-width: 0;
  padding: 0 var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-float);
  pointer-events: auto;
  flex: none;
  align-items: center;
  display: flex;

  &[hidden] {
    display: none;
  }

  &[data-end] {
    margin-left: auto;
  }

  &[data-bare], [data-flat] > & {
    box-shadow: none;
    background: none;
    padding: 0;
  }

  &[data-stretch] {
    flex: auto;
  }

  &:has( > [data-shrink]:not([hidden])) {
    flex: 0 auto;
  }

  & [data-toolbar-button] {
    --msui-header: var(--msui-line-button, calc(7 * var(--msui-unit)));
  }
}

.msui-item-line-item {
  --msui-button-height: var(--msui-line-button, calc(7 * var(--msui-unit)));
  white-space: nowrap;
  flex: none;
  align-items: center;
  display: flex;

  &[hidden] {
    display: none;
  }

  &:not([data-stretch]) {
    overflow: clip;
  }

  [data-bare] > & {
    overflow: visible;
  }

  &[data-shrink] {
    flex: 0 auto;
  }

  &[data-stretch] {
    flex: auto;
  }
}

.msui-item-line-buttons {
  flex: none;
  display: flex;

  &[hidden] {
    display: none;
  }
}

.msui-item-line-buttons.msui-item-line-buttons.msui-item-line-buttons > [role="toolbar"], .msui-item-line-buttons.msui-item-line-buttons.msui-item-line-buttons > [role="toolbar"] > [role="group"] {
  box-shadow: none;
  background: none;
  padding: 0;
}

.msui-item-line-item[data-apart]:not([hidden]):has( ~ :not([hidden])):after {
  content: "";
  width: 1px;
  height: var(--msui-icon);
  margin-inline: var(--msui-space-1);
  background: var(--msui-line-strong);
  flex: none;
  align-self: center;
}

.msui-item-line-line.msui-item-line-line.msui-item-line-line [role="toolbar"][aria-orientation][data-grouping="separators"] > [role="group"]:not([aria-label]):before {
  content: none;
}
}
`);
