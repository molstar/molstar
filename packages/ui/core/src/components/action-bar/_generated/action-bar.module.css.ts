/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from action-bar.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'bar': 'msui-action-bar-bar',
  'chevron': 'msui-action-bar-chevron',
  'slot': 'msui-action-bar-slot',
  'words': 'msui-action-bar-words',
} as const;

defineStyles('components/action-bar/action-bar.module.css', `@layer msui.components {
.msui-action-bar-slot {
  min-width: 0;
  display: flex;
}

.msui-action-bar-bar {
  align-items: center;
  gap: var(--msui-space-1);
  flex: 0 auto;
  min-width: 0;
  display: flex;

  & > button {
    flex: none;
  }

  & > button[hidden] {
    display: none;
  }
}

.msui-action-bar-chevron {
  display: inline-flex;
}

.msui-action-bar-bar[data-compact] > [data-has-icon] {
  & .msui-action-bar-words {
    display: none;
  }

  &:not([aria-haspopup]) {
    width: max(var(--msui-button-height), var(--msui-touch-target, 0px));
    padding: 0;
  }
}
}
`);
