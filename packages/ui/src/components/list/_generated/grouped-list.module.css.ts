/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from grouped-list.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'body': 'msui-list-grouped-list-body',
  'chevron': 'msui-list-grouped-list-chevron',
  'content': 'msui-list-grouped-list-content',
  'count': 'msui-list-grouped-list-count',
  'detail': 'msui-list-grouped-list-detail',
  'empty': 'msui-list-grouped-list-empty',
  'group': 'msui-list-grouped-list-group',
  'head': 'msui-list-grouped-list-head',
  'headLabel': 'msui-list-grouped-list-headLabel',
  'item': 'msui-list-grouped-list-item',
  'list': 'msui-list-grouped-list-list',
  'row': 'msui-list-grouped-list-row',
  'rows': 'msui-list-grouped-list-rows',
  'toggle': 'msui-list-grouped-list-toggle',
} as const;

defineStyles('components/list/grouped-list.module.css', `@layer msui.components {
.msui-list-grouped-list-list {
  flex: 1 1 0;
}

.msui-list-grouped-list-content {
  box-sizing: content-box;
  width: auto;
  padding-bottom: var(--msui-space-2);
  position: relative;
}

.msui-list-grouped-list-group {
  position: absolute;
  inset: 0 0 auto;
}

.msui-list-grouped-list-list[data-edge] .msui-list-grouped-list-group {
  right: var(--msui-scroll-edge, var(--msui-space-1));
}

.msui-list-grouped-list-head {
  z-index: 1;
  align-items: center;
  gap: var(--msui-space-2);
  height: var(--msui-row);
  padding-inline: var(--msui-inner);
  border-radius: var(--msui-radius-md);
  background: var(--msui-surface);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  cursor: default;
  display: flex;
  position: sticky;
  top: 0;

  &:hover {
    color: var(--msui-text);
  }

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-list-grouped-list-headLabel {
  white-space: nowrap;
  text-overflow: ellipsis;
  flex: 0 auto;
  min-width: 0;
  overflow: hidden;
}

.msui-list-grouped-list-count {
  color: var(--msui-text-subtle);
  font-variant-numeric: tabular-nums;
  flex: none;
}

.msui-list-grouped-list-body {
  inset: var(--msui-row) 0 auto;
  position: absolute;
  overflow: clip;
}

.msui-list-grouped-list-rows {
  position: relative;
}

.msui-list-grouped-list-row {
  contain: layout style;
  position: absolute;
  inset: 0 0 auto;
}

.msui-list-grouped-list-detail {
  padding-block: var(--msui-space-1);
  padding-inline: var(--msui-inner);
  position: absolute;
  inset: 0 0 auto;

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-list-grouped-list-item {
  cursor: default;

  &[data-lit], &[data-hover] {
    background: var(--msui-control-lit);
  }

  &:hover {
    background: var(--msui-control-hover);
  }

  &[aria-selected="true"] {
    background: var(--msui-control-active);
  }

  &:focus-visible {
    outline-offset: -2px;
  }

  &[data-muted] {
    opacity: .55;
  }
}

.msui-list-grouped-list-item[data-block="first"] {
  border-end-end-radius: 0;
  border-end-start-radius: 0;
}

.msui-list-grouped-list-item[data-block="middle"] {
  border-radius: 0;
}

.msui-list-grouped-list-item[data-block="last"] {
  border-start-start-radius: 0;
  border-start-end-radius: 0;
}

.msui-list-grouped-list-content[data-pressed] :is(.msui-list-grouped-list-item, .msui-list-grouped-list-head):focus-visible {
  outline: none;
}

.msui-list-grouped-list-toggle {
  cursor: pointer;
  margin-inline-start: auto;
  display: inline-flex;
}

.msui-list-grouped-list-chevron {
  color: var(--msui-text-subtle);
  transition: transform var(--msui-motion-fast) var(--msui-ease);
}

:is([aria-expanded="false"] > .msui-list-grouped-list-toggle, [aria-expanded="false"] > * > .msui-list-grouped-list-toggle) > .msui-list-grouped-list-chevron {
  transform: rotate(-90deg);
}

[dir="rtl"] :is([aria-expanded="false"] > .msui-list-grouped-list-toggle, [aria-expanded="false"] > * > .msui-list-grouped-list-toggle) > .msui-list-grouped-list-chevron {
  transform: rotate(90deg);
}

.msui-list-grouped-list-empty {
  height: var(--msui-row);
  padding-inline: var(--msui-inner);
  color: var(--msui-text-muted);
  align-items: center;
  display: flex;
}
}
`);
