/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from log-view.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'count': 'msui-log-log-view-count',
  'entries': 'msui-log-log-view-entries',
  'filters': 'msui-log-log-view-filters',
  'kind': 'msui-log-log-view-kind',
  'kinds': 'msui-log-log-view-kinds',
  'log': 'msui-log-log-view-log',
  'more': 'msui-log-log-view-more',
  'moreGroup': 'msui-log-log-view-moreGroup',
  'row': 'msui-log-log-view-row',
  'search': 'msui-log-log-view-search',
  'tally': 'msui-log-log-view-tally',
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
