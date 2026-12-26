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
  'label': 'msui-context-menu-label',
  'menu': 'msui-context-menu-menu',
  'row': 'msui-context-menu-row',
  'rows': 'msui-context-menu-rows',
  'separator': 'msui-context-menu-separator',
  'slot': 'msui-context-menu-slot',
} as const;

defineStyles('components/context-menu/context-menu.module.css', `@layer msui.components {
.msui-context-menu-menu {
  --msui-icon-size: var(--msui-icon-sm);
  --msui-icon-slack: calc((var(--msui-icon-slot) - var(--msui-icon-size)) / 2);
  z-index: var(--msui-z-overlay);
  min-width: 180px;
  max-width: min(320px, var(--msui-float-width, 320px));
  max-height: var(--msui-float-height, 100vh);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-overlay);
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  --msui-rise-x: 0px;
  --msui-rise-y: calc(-1 * var(--msui-rise));
  animation: msui-float-in var(--msui-motion-fast) var(--msui-ease);
  border: 0;
  flex-direction: column;
  margin: 0;
  padding: 0;
  display: flex;
  position: fixed;
  inset: 0 auto auto 0;
  overflow: hidden;

  &:focus {
    outline: none;
  }
}

.msui-context-menu-menu:where([data-hosted]) {
  animation: none;
  position: static;
}

.msui-context-menu-rows {
  padding: var(--msui-space-1) var(--msui-surface-pad);
  display: grid;
}

.msui-context-menu-row {
  align-items: center;
  column-gap: var(--msui-icon-gap);
  min-height: var(--msui-row);
  padding: calc((var(--msui-row) - var(--msui-leading-sm)) / 2) var(--msui-inner);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text);
  text-align: left;
  grid-template-columns: auto 1fr;
  display: grid;

  [data-icons] & {
    grid-template-columns: var(--msui-icon-slot) auto 1fr;
    padding-inline-start: calc(var(--msui-inner) - var(--msui-icon-slack));
  }

  & > :last-child {
    justify-self: end;
  }

  &:hover:not([aria-disabled="true"]), &[aria-expanded="true"], &:focus-visible {
    background: var(--msui-control-hover);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }

  &[role="menuitemradio"][aria-checked="true"] {
    color: var(--msui-accent-strong);
  }

  &[data-danger] {
    color: color-mix(in oklab, var(--msui-danger), var(--msui-text) 40%);
  }

  &[aria-disabled="true"] {
    color: var(--msui-text-subtle);
    cursor: default;
  }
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

.msui-context-menu-label {
  overflow-wrap: break-word;
  min-width: 0;
}

.msui-context-menu-row:is([aria-disabled="true"], [data-failed])[aria-description]:after {
  content: attr(aria-description);
  content: attr(aria-description) / "";
  max-width: 240px;
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  overflow-wrap: break-word;
  grid-area: 2 / 1 / auto / -1;
}

[data-icons] .msui-context-menu-row:is([aria-disabled="true"], [data-failed])[aria-description]:after {
  grid-column: 2 / -1;
}

.msui-context-menu-menu[data-narrow] .msui-context-menu-row {
  grid-template-columns: minmax(0, 1fr) fit-content(50%);
}

.msui-context-menu-menu[data-narrow][data-icons] .msui-context-menu-row {
  grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr) fit-content(50%);
}

.msui-context-menu-hint {
  color: var(--msui-text-subtle);
  font-family: inherit;
  font-size: var(--msui-text-xs);
  text-align: end;
  overflow-wrap: break-word;
  padding-inline-start: var(--msui-space-2);

  &:is(kbd) {
    white-space: nowrap;
    justify-self: end;

    @media (hover: none) and (pointer: coarse) {
      display: none;
    }
  }
}

.msui-context-menu-check {
  --msui-icon-size: var(--msui-icon-sm);
  width: var(--msui-icon-slot);
  flex: none;
  justify-content: center;
  align-items: center;
  padding-inline-start: var(--msui-space-2);
  display: inline-flex;

  [aria-checked="false"] & > * {
    visibility: hidden;
  }
}

.msui-context-menu-heading {
  padding: var(--msui-space-2) var(--msui-inner) var(--msui-space-1);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);

  [data-icons] & {
    padding-inline-start: calc(var(--msui-inner) - var(--msui-icon-slack) + var(--msui-indent));
  }

  &[data-first] {
    padding-top: var(--msui-space-1);
  }
}
}
`);
