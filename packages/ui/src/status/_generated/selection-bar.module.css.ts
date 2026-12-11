/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from selection-bar.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'action': 'msui-status-selection-bar-action',
  'bar': 'msui-status-selection-bar-bar',
  'count': 'msui-status-selection-bar-count',
  'fixed': 'msui-status-selection-bar-fixed',
  'label': 'msui-status-selection-bar-label',
  'more': 'msui-status-selection-bar-more',
  'narrow': 'msui-status-selection-bar-narrow',
  'summary': 'msui-status-selection-bar-summary',
  'text': 'msui-status-selection-bar-text',
  'words': 'msui-status-selection-bar-words',
} as const;

defineStyles('status/selection-bar.module.css', `@layer msui.components {
.msui-status-selection-bar-summary {
  --msui-icon-size: var(--msui-icon-sm);
  --msui-summary-button: var(--msui-button-height, var(--msui-row));
  align-items: center;
  gap: var(--msui-space-1);
  min-width: 0;
  max-width: 100%;
  color: var(--msui-text);
  white-space: nowrap;
  flex-wrap: nowrap;
  display: inline-flex;
  overflow: clip;
}

.msui-status-selection-bar-summary > .msui-status-selection-bar-fixed {
  --msui-button-height: var(--msui-summary-button);
}

.msui-status-selection-bar-bar {
  --msui-button-height: var(--msui-row);
  height: var(--msui-header);
  padding-inline: var(--msui-space-1);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-shadow-float);
  flex-wrap: nowrap;
  overflow: clip;
}

.msui-status-selection-bar-words, .msui-status-selection-bar-narrow, .msui-status-selection-bar-more {
  align-items: center;
  gap: var(--msui-space-1);
  min-width: 0;
  height: var(--msui-summary-button);
  padding: 0 var(--msui-space-2);
  border-radius: var(--msui-radius-md);
  color: inherit;
  font: inherit;
  font-size: var(--msui-text-md);
  line-height: var(--msui-leading-md);
  background: none;
  border: 0;
  display: inline-flex;

  &:not([aria-disabled="true"]) {
    cursor: pointer;
  }

  &:not([aria-disabled="true"]):hover {
    background: var(--msui-control-hover);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-status-selection-bar-summary[data-size="sm"] :is(.msui-status-selection-bar-words, .msui-status-selection-bar-narrow, .msui-status-selection-bar-more) {
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
}

.msui-status-selection-bar-words {
  flex: 0 1000 auto;
  overflow: clip;
}

.msui-status-selection-bar-narrow {
  flex: 0 auto;
  overflow: clip;
}

.msui-status-selection-bar-more {
  width: var(--msui-summary-button);
  flex: none;
  justify-content: center;
  padding: 0;
}

.msui-status-selection-bar-fixed {
  flex: none;
}

.msui-status-selection-bar-action {
  justify-content: center;
}

.msui-status-selection-bar-label {
  display: contents;
}

.msui-status-selection-bar-summary[data-compact] .msui-status-selection-bar-action[data-has-icon] {
  width: max(var(--msui-button-height), var(--msui-touch-target, 0px));
  padding: 0;

  & .msui-status-selection-bar-label {
    display: none;
  }
}

.msui-status-selection-bar-text {
  text-overflow: ellipsis;
  min-width: 0;
  overflow: hidden;
}

.msui-status-selection-bar-count {
  color: var(--msui-text-muted);
  font-variant-numeric: tabular-nums;
  flex: none;
}
}
`);
