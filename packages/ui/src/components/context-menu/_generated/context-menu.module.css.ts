/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from context-menu.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'check': 'msui-context-menu-check',
  'heading': 'msui-context-menu-heading',
  'hint': 'msui-context-menu-hint',
  'keys': 'msui-context-menu-keys',
  'label': 'msui-context-menu-label',
  'menu': 'msui-context-menu-menu',
  'row': 'msui-context-menu-row',
  'separator': 'msui-context-menu-separator',
  'slot': 'msui-context-menu-slot',
  'step': 'msui-context-menu-step',
  'swatch': 'msui-context-menu-swatch',
  'title': 'msui-context-menu-title',
  'titleText': 'msui-context-menu-titleText',
} as const;

defineStyles('components/context-menu/context-menu.module.css', `@layer msui.components {
.msui-context-menu-menu {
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

.msui-context-menu-menu:where([popover]) {
  max-height: calc(100vh - 2 * var(--msui-space-1));
}

.msui-context-menu-menu:where([data-hosted]) {
  max-height: calc(100vh - var(--msui-space-4));
  animation: none;
  position: static;
  overflow-y: auto;
}

.msui-context-menu-row {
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

.msui-context-menu-row:focus-visible, .msui-context-menu-step:focus-visible {
  outline: 2px solid var(--msui-focus);
  outline-offset: -2px;
}

.msui-context-menu-separator {
  height: 1px;
  margin: var(--msui-space-1) calc(-1 * var(--msui-surface-pad));
  background: var(--msui-line);
}

.msui-context-menu-slot {
  width: var(--msui-icon-slot);
  height: var(--msui-icon);
  justify-content: center;
  align-items: center;
  display: inline-flex;
}

.msui-context-menu-swatch {
  width: var(--msui-icon-sm);
  height: var(--msui-icon-sm);
  border-radius: var(--msui-radius-sm);
  box-shadow: inset 0 0 0 1px var(--msui-line);
}

.msui-context-menu-title {
  max-width: 280px;
  padding: var(--msui-space-1) var(--msui-inner);
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  text-overflow: ellipsis;
  white-space: nowrap;
  overflow: hidden;
}

.msui-context-menu-title[data-tools] {
  align-items: center;
  gap: var(--msui-space-1);
  display: flex;
}

.msui-context-menu-titleText {
  text-overflow: ellipsis;
  flex: 1;
  overflow: hidden;
}

.msui-context-menu-step {
  --msui-icon-size: var(--msui-icon-sm);
  width: var(--msui-icon-slot);
  height: var(--msui-icon-slot);
  border-radius: var(--msui-radius-sm);
  color: var(--msui-text-muted);
  flex: none;
  justify-content: center;
  align-items: center;
  display: inline-flex;

  &:hover, &:focus-visible {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }
}

.msui-context-menu-label {
  white-space: nowrap;
}

.msui-context-menu-menu[data-narrow] > .msui-context-menu-row {
  grid-template-columns: minmax(0, 1fr) auto;
}

.msui-context-menu-menu[data-narrow][data-icons] > .msui-context-menu-row {
  grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr) auto;
}

.msui-context-menu-menu[data-narrow] .msui-context-menu-label {
  text-overflow: ellipsis;
  overflow: hidden;
}

.msui-context-menu-keys {
  color: var(--msui-text-subtle);
  font-family: inherit;
  font-size: var(--msui-text-xs);
  padding-inline-start: var(--msui-space-2);
}

.msui-context-menu-hint {
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  padding-inline-start: var(--msui-space-2);
}

.msui-context-menu-check {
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

.msui-context-menu-heading {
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
