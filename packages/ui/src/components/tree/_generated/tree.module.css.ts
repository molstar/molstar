/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from tree.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'chevron': 'msui-tree-chevron',
  'content': 'msui-tree-content',
  'fold': 'msui-tree-fold',
  'foldInner': 'msui-tree-foldInner',
  'item': 'msui-tree-item',
  'row': 'msui-tree-row',
  'toggle': 'msui-tree-toggle',
  'tree': 'msui-tree-tree',
} as const;

defineStyles('components/tree/tree.module.css', `@layer msui.components {
.msui-tree-tree {
  flex: 1 1 0;
}

[data-view-part="fit"] > .msui-tree-tree {
  min-height: calc(5 * var(--msui-row) + var(--msui-space-2));
  flex: 0 auto;
}

[data-view-part="fit"]:has( > .msui-tree-tree) {
  min-height: calc(5 * var(--msui-row) + var(--msui-space-2));
}

.msui-tree-content {
  contain: strict;
  box-sizing: content-box;
  width: auto;
  padding-bottom: var(--msui-space-2);
  position: relative;
}

.msui-tree-row {
  contain: layout style;
  position: absolute;
  inset: 0 0 auto;
}

.msui-tree-fold {
  position: absolute;
  inset: 0 0 auto;
  overflow: clip;
}

.msui-tree-foldInner {
  position: absolute;
  inset: 0;
}

.msui-tree-tree[data-edge] .msui-tree-row, .msui-tree-tree[data-edge] .msui-tree-fold {
  right: var(--msui-scroll-edge, var(--msui-space-1));
}

.msui-tree-tree[data-edge] .msui-tree-fold .msui-tree-row {
  right: 0;
}

.msui-tree-item {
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

  &[data-link] {
    color: var(--msui-accent);
    cursor: pointer;
  }

  &[data-link]:hover, &[data-link]:focus-visible {
    color: var(--msui-accent-strong);
    text-underline-offset: 3px;
    text-decoration: underline;
  }
}

.msui-tree-item[data-block="first"] {
  border-end-end-radius: 0;
  border-end-start-radius: 0;
}

.msui-tree-item[data-block="middle"] {
  border-radius: 0;
}

.msui-tree-item[data-block="last"] {
  border-start-start-radius: 0;
  border-start-end-radius: 0;
}

.msui-tree-content[data-pressed] .msui-tree-item:focus-visible {
  outline: none;
}

.msui-tree-toggle {
  cursor: pointer;
  display: inline-flex;
}

.msui-tree-toggle[data-tree-empty] {
  opacity: .5;
}

.msui-tree-toggle[data-tree-empty]:not([data-tree-toggle]) {
  cursor: default;

  & .msui-tree-chevron {
    transform: rotate(-90deg);

    [dir="rtl"] & {
      transform: rotate(90deg);
    }
  }
}

.msui-tree-chevron {
  color: var(--msui-text-subtle);
  transition: transform var(--msui-motion-fast) var(--msui-ease);

  [aria-expanded="false"] & {
    transform: rotate(-90deg);
  }

  [dir="rtl"] [aria-expanded="false"] & {
    transform: rotate(90deg);
  }
}

.msui-tree-content[data-moving] {
  cursor: grabbing;
  user-select: none;
}

.msui-tree-row[data-dragging] {
  opacity: .5;
}

.msui-tree-row[data-drop]:after {
  content: "";
  inset-inline: var(--msui-inner);
  background: var(--msui-accent);
  pointer-events: none;
  border-radius: 1px;
  height: 2px;
  position: absolute;
}

.msui-tree-row[data-drop="before"]:after {
  top: -1px;
}

.msui-tree-row[data-drop="after"]:after {
  bottom: -1px;
}

.msui-tree-row[data-drop="into"]:after {
  border: 2px solid var(--msui-accent);
  border-radius: var(--msui-radius-md);
  background: none;
  height: auto;
  inset: 0;
}

.msui-tree-row[data-drop][data-drop-refused]:after {
  background: repeating-linear-gradient(to right, var(--msui-text-muted) 0 4px, transparent 4px 7px);
}

.msui-tree-row[data-drop="into"][data-drop-refused]:after {
  border-style: dashed;
  border-color: var(--msui-text-muted);
  background: none;
}
}
`);
