/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from action-footer.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'apply': 'msui-action-footer-apply',
  'dismiss': 'msui-action-footer-dismiss',
  'footer': 'msui-action-footer-footer',
  'info': 'msui-action-footer-info',
  'reason': 'msui-action-footer-reason',
  'reset': 'msui-action-footer-reset',
  'secondary': 'msui-action-footer-secondary',
} as const;

defineStyles('components/action-footer/action-footer.module.css', `@layer msui.components {
.msui-action-footer-footer {
  height: var(--msui-row);
  padding-inline: var(--msui-inner);
  font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  --msui-icon-size: var(--msui-icon);
  align-items: center;
  display: flex;
}

.msui-action-footer-reset, .msui-action-footer-dismiss, .msui-action-footer-secondary, .msui-action-footer-apply {
  height: var(--msui-control-height);
  border-radius: var(--msui-radius-md);
  font: inherit;
  cursor: pointer;
  background: none;
  border: 0;
  align-items: center;
  display: flex;

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }

  &[aria-disabled="true"] {
    color: var(--msui-text-subtle);
    cursor: default;
  }
}

.msui-action-footer-reset {
  width: var(--msui-control-height);
  margin-inline: calc((var(--msui-icon-slot) - var(--msui-control-height)) / 2);
  color: var(--msui-text-subtle);
  flex: none;
  justify-content: center;
  padding: 0;

  &:hover, &:focus-visible {
    color: var(--msui-text);
  }
}

.msui-action-footer-info {
  color: var(--msui-text-subtle);
  font-variant-numeric: tabular-nums;
  flex: 1;
  margin-inline-end: var(--msui-space-1);
}

.msui-action-footer-reset + .msui-action-footer-info {
  margin-inline-start: var(--msui-icon-gap);
}

.msui-action-footer-info:has( + .msui-action-footer-dismiss) {
  flex: 0 auto;
}

.msui-action-footer-dismiss {
  width: var(--msui-control-height);
  color: var(--msui-text-subtle);
  flex: none;
  justify-content: center;
  margin-inline-end: auto;
  padding: 0;

  &:hover, &:focus-visible {
    color: var(--msui-text);
  }
}

.msui-action-footer-apply {
  gap: var(--msui-icon-gap);
  padding-inline: var(--msui-control-inset);
  background: color-mix(in oklab, var(--msui-accent), transparent 84%);
  box-shadow: inset 0 0 0 1px var(--msui-field-edge);
  color: var(--msui-accent-strong);
  font-weight: var(--msui-weight-strong);
  flex: none;
  margin-inline-start: auto;

  &:hover:not([aria-disabled="true"]) {
    background: color-mix(in oklab, var(--msui-accent), transparent 76%);
  }

  &:active:not([aria-disabled="true"]), &[aria-busy="true"] {
    background: color-mix(in oklab, var(--msui-accent), transparent 70%);
  }
}

.msui-action-footer-secondary {
  min-width: 0;
  padding-inline: var(--msui-control-inset);
  background: var(--msui-control);
  box-shadow: inset 0 0 0 1px var(--msui-field-edge);
  color: var(--msui-text);
  flex: 0 auto;
  margin-inline-end: var(--msui-space-1);

  &[aria-disabled="true"] {
    color: var(--msui-text-subtle);
    cursor: default;
  }

  &:hover:not([aria-disabled="true"]) {
    background: var(--msui-control-hover);
  }

  &:active:not([aria-disabled="true"]), &[aria-busy="true"] {
    background: var(--msui-control-active);
  }
}

.msui-action-footer-footer:not(:has(.msui-action-footer-info)) .msui-action-footer-secondary {
  margin-inline-start: auto;
}

.msui-action-footer-secondary ~ .msui-action-footer-apply {
  margin-inline-start: 0;
}

.msui-action-footer-apply[data-failed], .msui-action-footer-secondary[data-failed] {
  color: var(--msui-danger);
}

.msui-action-footer-reason {
  clip-path: inset(50%);
  white-space: nowrap;
  width: 1px;
  height: 1px;
  position: absolute;
  overflow: hidden;
}
}
`);
