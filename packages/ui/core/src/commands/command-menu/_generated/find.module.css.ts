/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from find.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'all': 'msui-command-menu-find-all',
  'box': 'msui-command-menu-find-box',
  'caption': 'msui-command-menu-find-caption',
  'count': 'msui-command-menu-find-count',
  'error': 'msui-command-menu-find-error',
  'more': 'msui-command-menu-find-more',
  'note': 'msui-command-menu-find-note',
  'title': 'msui-command-menu-find-title',
} as const;

defineStyles('commands/command-menu/find.module.css', `@layer msui.components {
.msui-command-menu-find-box.msui-command-menu-head {
  border-bottom: 0;
}

.msui-command-menu-find-note {
  min-height: calc(var(--msui-leading-xs) + var(--msui-space-1) + 1px);
  padding: 0 var(--msui-inset) var(--msui-space-1);
  border-bottom: 1px solid var(--msui-line);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  flex: none;
  margin: 0;
  padding-inline-start: calc(var(--msui-inset) + var(--msui-icon-slot) + var(--msui-icon-gap));

  &[data-error] {
    color: var(--msui-danger);
  }
}

.msui-command-menu-find-caption {
  gap: var(--msui-space-1);
}

.msui-command-menu-find-title {
  text-overflow: ellipsis;
  white-space: nowrap;
  min-width: 0;
  overflow: hidden;
}

.msui-command-menu-find-count {
  font-variant-numeric: tabular-nums;
  flex: none;
}

.msui-command-menu-find-all.msui-command-menu-row:where(:not([aria-disabled])) {
  color: var(--msui-text-muted);
}

.msui-command-menu-find-more {
  --msui-icon-size: var(--msui-icon-sm);
  width: var(--msui-row);
  height: var(--msui-row);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text-subtle);
  cursor: pointer;
  opacity: 0;
  justify-content: center;
  align-items: center;
  margin-inline-start: var(--msui-space-1);
  display: inline-flex;

  [role="option"]:hover > &, [role="option"][aria-selected="true"] > & {
    opacity: 1;
  }

  &:hover {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }
}

.msui-command-menu-find-error {
  padding: var(--msui-space-1) var(--msui-inset);
  color: var(--msui-danger);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  padding-inline-start: calc(var(--msui-inner) + var(--msui-icon-slot) + var(--msui-icon-gap));
}
}
`);
