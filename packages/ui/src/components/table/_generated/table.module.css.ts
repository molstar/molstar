/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from table.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'arrow': 'msui-table-arrow',
  'body': 'msui-table-body',
  'cell': 'msui-table-cell',
  'content': 'msui-table-content',
  'edge': 'msui-table-edge',
  'empty': 'msui-table-empty',
  'emptyRow': 'msui-table-emptyRow',
  'grid': 'msui-table-grid',
  'head': 'msui-table-head',
  'header': 'msui-table-header',
  'label': 'msui-table-label',
  'row': 'msui-table-row',
  'table': 'msui-table-table',
  'trail': 'msui-table-trail',
  'window': 'msui-table-window',
} as const;

defineStyles('components/table/table.module.css', `@layer msui.components {
.msui-table-table {
  flex: 1 1 0;
}

.msui-table-content {
  position: relative;
}

.msui-table-grid {
  position: relative;

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-table-header {
  z-index: 1;
  height: calc(7 * var(--msui-unit));
  border-bottom: 1px solid var(--msui-line);
  background: var(--msui-surface);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  display: flex;
  position: sticky;
  top: 0;
}

.msui-table-head {
  align-items: center;
  gap: var(--msui-space-1);
  min-width: 0;
  padding-inline: var(--msui-inner);
  box-sizing: border-box;
  cursor: default;
  flex: none;
  display: flex;
  position: relative;

  &[data-sortable]:hover {
    color: var(--msui-text);
  }

  &[data-align="end"] {
    justify-content: flex-end;
  }

  &[data-align="center"] {
    justify-content: center;
  }

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-table-label {
  white-space: nowrap;
  text-overflow: ellipsis;
  min-width: 0;
  overflow: hidden;
}

.msui-table-arrow {
  --msui-icon-size: var(--msui-icon-sm);
  flex: none;
  display: none;

  .msui-table-head[aria-sort] > & {
    display: inline-block;
  }

  .msui-table-head[aria-sort="descending"] > & {
    transform: rotate(180deg);
  }
}

.msui-table-edge {
  z-index: 1;
  width: var(--msui-space-2);
  cursor: col-resize;
  touch-action: none;
  position: absolute;
  inset-block: 0;
  inset-inline-end: calc(-1 * var(--msui-space-1));

  &:hover {
    background: linear-gradient(var(--msui-line-strong), var(--msui-line-strong)) center / 1px 100% no-repeat;
  }
}

.msui-table-trail {
  min-width: 0;
  padding-inline: var(--msui-inner);
  white-space: nowrap;
  color: var(--msui-text-subtle);
  font-variant-numeric: tabular-nums;
  flex: 1 1 0;
  justify-content: flex-end;
  align-items: center;
  display: flex;
  overflow: hidden;
}

.msui-table-body {
  contain: strict;
  width: 100%;
  position: relative;
}

.msui-table-window {
  will-change: transform;
  background-color: var(--msui-surface);
  position: absolute;
  inset: 0 0 auto;
}

.msui-table-row {
  height: var(--msui-row);
  border-radius: var(--msui-radius-md);
  cursor: default;
  display: flex;

  &:hover {
    background: var(--msui-control-hover);
  }

  &[aria-selected="true"] {
    background: var(--msui-control-active);
  }

  &[data-block="first"] {
    border-end-end-radius: 0;
    border-end-start-radius: 0;
  }

  &[data-block="middle"] {
    border-radius: 0;
  }

  &[data-block="last"] {
    border-start-start-radius: 0;
    border-start-end-radius: 0;
  }
}

.msui-table-cell {
  min-width: 0;
  line-height: var(--msui-row);
  padding-inline: var(--msui-inner);
  box-sizing: border-box;
  white-space: nowrap;
  text-overflow: ellipsis;
  flex: none;
  overflow: hidden;

  &[data-align="end"] {
    text-align: end;
    font-variant-numeric: tabular-nums;
  }

  &[data-align="center"] {
    text-align: center;
  }

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-table-emptyRow {
  height: var(--msui-row);
  display: flex;
}

.msui-table-empty {
  min-width: 0;
  padding-inline: var(--msui-inner);
  color: var(--msui-text-muted);
  flex: auto;
  align-items: center;
  display: flex;

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-table-grid[data-msui-fitting] .msui-table-head:not([aria-sort]) > .msui-table-arrow {
  visibility: hidden;
  display: inline-block;
}
}
`);
