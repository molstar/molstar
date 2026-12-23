/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from step-list.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'list': 'msui-playback-step-list-list',
  'listIndex': 'msui-playback-step-list-listIndex',
  'listItems': 'msui-playback-step-list-listItems',
  'listRow': 'msui-playback-step-list-listRow',
  'listRows': 'msui-playback-step-list-listRows',
  'listRowsContent': 'msui-playback-step-list-listRowsContent',
} as const;

defineStyles('components/playback/step-list.module.css', `@layer msui.components {
.msui-playback-step-list-list {
  gap: var(--msui-space-1);
  min-width: 240px;
  padding: 0 var(--msui-surface-pad) var(--msui-surface-pad);
  display: grid;
}

.msui-playback-step-list-listRows {
  max-height: 216px;
}

.msui-playback-step-list-listRowsContent {
  grid-template-columns: minmax(0, 1fr);
  display: grid;
}

.msui-playback-step-list-listItems {
  grid-template-columns: minmax(0, 1fr);
  margin: 0;
  padding: 0;
  list-style: none;
  display: grid;
}

.msui-playback-step-list-listRow {
  grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr);
  align-items: center;
  column-gap: var(--msui-icon-gap);
  width: 100%;
  height: var(--msui-row);
  padding: 0 var(--msui-inner);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text-muted);
  font: inherit;
  text-align: start;
  cursor: pointer;
  background: none;
  border: 0;
  display: grid;

  &:hover {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }

  &[aria-current] {
    color: var(--msui-accent);
  }

  &:focus-visible {
    outline-offset: -2px;
  }
}

.msui-playback-step-list-listIndex {
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  font-variant-numeric: tabular-nums;
  text-align: end;
}
}
`);
