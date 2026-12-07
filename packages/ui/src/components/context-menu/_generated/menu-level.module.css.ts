/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from menu-level.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'check': 'msui-context-menu-menu-level-check',
  'heading': 'msui-context-menu-menu-level-heading',
  'hint': 'msui-context-menu-menu-level-hint',
  'keys': 'msui-context-menu-menu-level-keys',
  'label': 'msui-context-menu-menu-level-label',
  'menu': 'msui-context-menu-menu-level-menu',
  'row': 'msui-context-menu-menu-level-row',
  'separator': 'msui-context-menu-menu-level-separator',
  'slot': 'msui-context-menu-menu-level-slot',
} as const;

defineStyles('components/context-menu/menu-level.module.css', `@layer msui.components {
.msui-context-menu-menu-level-menu {
  --msui-icon-size: var(--msui-icon-sm);
  z-index: var(--msui-z-overlay);
  min-width: 180px;
  padding: var(--msui-space-1) var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-overlay);
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  --msui-rise-x: 0px;
  --msui-rise-y: calc(-1 * var(--msui-rise));
  animation: msui-float-in var(--msui-motion-fast) var(--msui-ease);
  border: 0;
  margin: 0;
  display: grid;
  position: fixed;
  inset: 0 auto auto 0;

  &:focus {
    outline: none;
  }
}

.msui-context-menu-menu-level-menu:where([popover]) {
  max-height: calc(100vh - 2 * var(--msui-space-1));
}

.msui-context-menu-menu-level-menu:where([data-hosted]) {
  max-height: calc(100vh - var(--msui-space-4));
  animation: none;
  position: static;
  overflow-y: auto;
}

.msui-context-menu-menu-level-row {
  align-items: center;
  column-gap: var(--msui-icon-gap);
  height: var(--msui-row);
  padding-inline: var(--msui-inner);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text);
  text-align: left;
  grid-template-columns: 1fr auto;
  display: grid;

  [data-icons] > & {
    grid-template-columns: var(--msui-icon-slot) 1fr auto;
  }

  &:hover:not([aria-disabled="true"]), &[aria-expanded="true"], &:focus-visible {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }

  &[role="menuitemradio"][aria-checked="true"] {
    color: var(--msui-accent-strong);
  }

  &[aria-disabled="true"] {
    color: var(--msui-text-subtle);
    cursor: default;
  }
}

.msui-context-menu-menu-level-row:focus-visible {
  outline: 2px solid var(--msui-focus);
  outline-offset: -2px;
}

.msui-context-menu-menu-level-separator {
  height: 1px;
  margin: var(--msui-space-1) calc(-1 * var(--msui-surface-pad));
  background: var(--msui-line);
}

.msui-context-menu-menu-level-slot {
  width: var(--msui-icon-slot);
  height: var(--msui-icon);
  justify-content: center;
  align-items: center;
  display: inline-flex;
}

.msui-context-menu-menu-level-label {
  white-space: nowrap;
}

.msui-context-menu-menu-level-menu[data-narrow] > .msui-context-menu-menu-level-row {
  grid-template-columns: minmax(0, 1fr) auto;
}

.msui-context-menu-menu-level-menu[data-narrow][data-icons] > .msui-context-menu-menu-level-row {
  grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr) auto;
}

.msui-context-menu-menu-level-menu[data-narrow] .msui-context-menu-menu-level-label {
  text-overflow: ellipsis;
  overflow: hidden;
}

.msui-context-menu-menu-level-keys {
  color: var(--msui-text-subtle);
  font-family: inherit;
  font-size: var(--msui-text-xs);
  padding-inline-start: var(--msui-space-2);
}

.msui-context-menu-menu-level-hint {
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  padding-inline-start: var(--msui-space-2);
}

.msui-context-menu-menu-level-check {
  --msui-icon-size: var(--msui-icon-sm);
  width: var(--msui-icon-slot);
  justify-content: center;
  align-items: center;
  padding-inline-start: var(--msui-space-2);
  display: inline-flex;

  [aria-checked="false"] > & > *, [aria-checked="false"] > * > & > * {
    visibility: hidden;
  }
}

.msui-context-menu-menu-level-heading {
  padding: var(--msui-space-2) var(--msui-inner) var(--msui-space-1);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);

  [data-icons] > & {
    padding-inline-start: calc(var(--msui-inner) + var(--msui-indent));
  }

  &[data-first] {
    padding-top: var(--msui-space-1);
  }
}
}
`);
