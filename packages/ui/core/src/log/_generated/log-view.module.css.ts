/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from log-view.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'action': 'msui-log-log-view-action',
  'count': 'msui-log-log-view-count',
  'entries': 'msui-log-log-view-entries',
  'filters': 'msui-log-log-view-filters',
  'kind': 'msui-log-log-view-kind',
  'kinds': 'msui-log-log-view-kinds',
  'log': 'msui-log-log-view-log',
  'more': 'msui-log-log-view-more',
  'moreGroup': 'msui-log-log-view-moreGroup',
  'open': 'msui-log-log-view-open',
  'row': 'msui-log-log-view-row',
  'search': 'msui-log-log-view-search',
  'tally': 'msui-log-log-view-tally',
  'whole': 'msui-log-log-view-whole',
  'wholeAction': 'msui-log-log-view-wholeAction',
  'wholeBox': 'msui-log-log-view-wholeBox',
  'wholeDetail': 'msui-log-log-view-wholeDetail',
  'wholeFacts': 'msui-log-log-view-wholeFacts',
  'wholeHead': 'msui-log-log-view-wholeHead',
  'wholeText': 'msui-log-log-view-wholeText',
} as const;

defineStyles('log/log-view.module.css', `@layer msui.components {
.msui-log-log-view-log {
  gap: var(--msui-space-2);
  flex-direction: column;
  flex: 1 1 0;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-log-log-view-filters {
  flex-wrap: wrap;
  flex: none;
}

.msui-log-log-view-kinds {
  flex-wrap: wrap;
  flex: none;
  display: flex;
}

.msui-log-log-view-search.msui-text-input-input {
  flex: 8rem;
  min-width: 8rem;
}

.msui-log-log-view-entries {
  flex: 1 1 0;
  min-height: 0;
}

.msui-log-log-view-row {
  isolation: isolate;
  position: relative;

  &:hover {
    background: var(--msui-control-hover);
  }

  &[data-reading] {
    background: var(--msui-control-active);
  }

  &[data-kind="error"] .msui-log-log-view-kind {
    color: var(--msui-danger);
  }

  &[data-kind="warning"] .msui-log-log-view-kind {
    color: var(--msui-warning);
  }

  &[data-kind="success"] .msui-log-log-view-kind {
    color: var(--msui-success);
  }

  &[data-kind="debug"] {
    color: var(--msui-text-muted);
  }
}

.msui-log-log-view-kind {
  color: var(--msui-text-subtle);
}

.msui-log-log-view-open {
  z-index: -1;
  border-radius: inherit;
  background: none;
  border: 0;
  padding: 0;
  position: absolute;
  inset: 0;

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-log-log-view-count, .msui-log-log-view-action {
  margin-inline-start: var(--msui-space-2);
}

.msui-log-log-view-wholeBox {
  border-top: 1px solid var(--msui-line);
  flex: none;
  max-height: 50%;
}

.msui-log-log-view-whole {
  padding: var(--msui-space-1) var(--msui-inner) var(--msui-space-2);
  user-select: text;

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }

  &[data-kind="error"] .msui-log-log-view-kind {
    color: var(--msui-danger);
  }

  &[data-kind="warning"] .msui-log-log-view-kind {
    color: var(--msui-warning);
  }

  &[data-kind="success"] .msui-log-log-view-kind {
    color: var(--msui-success);
  }

  & p {
    overflow-wrap: anywhere;
    white-space: pre-wrap;
    margin: 0;
  }
}

.msui-log-log-view-wholeHead {
  --msui-icon-size: var(--msui-icon);
  align-items: flex-start;
  gap: var(--msui-icon-gap);
  display: flex;

  & > .msui-log-log-view-kind {
    margin-top: var(--msui-space-1);
    flex: none;
  }
}

.msui-log-log-view-wholeText {
  min-width: 0;
  padding-block: calc((var(--msui-row) - 1lh) / 2);
  flex: 1;
}

.msui-log-log-view-wholeDetail, .msui-log-log-view-wholeFacts {
  color: var(--msui-text-muted);
}

.msui-log-log-view-wholeFacts {
  font-size: var(--msui-text-xs);
}

.msui-log-log-view-wholeAction {
  margin-top: var(--msui-space-2);
}

.msui-log-log-view-count {
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  font-variant-numeric: tabular-nums;
  flex: none;
}

.msui-log-log-view-tally {
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  font-variant-numeric: tabular-nums;

  &:empty {
    display: none;
  }
}

.msui-log-log-view-more {
  gap: var(--msui-space-2);
  flex-direction: column;
  display: flex;
}

.msui-log-log-view-moreGroup {
  flex-direction: column;
  align-items: stretch;
  display: flex;

  & + & {
    padding-top: var(--msui-space-2);
    border-top: 1px solid var(--msui-line);
  }
}
}
`);
