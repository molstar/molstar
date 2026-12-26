/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from view-split.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'bottom': 'msui-view-view-split-bottom',
  'divider': 'msui-view-view-split-divider',
  'split': 'msui-view-view-split-split',
  'top': 'msui-view-view-split-top',
} as const;

defineStyles('components/view/view-split.module.css', `@layer msui.components {
.msui-view-view-split-split {
  flex-direction: column;
  flex: 1 1 0;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-view-view-split-top, .msui-view-view-split-bottom {
  min-width: 0;
  min-height: 0;
  flex-direction: column;
  flex: 1 1 0;
  margin-inline-end: calc(-1 * var(--msui-scroll-edge, var(--msui-space-1)));
  padding-inline-end: var(--msui-scroll-edge, var(--msui-space-1));
  display: flex;
  overflow: hidden;
  container-type: size;
}

.msui-view-view-split-split[data-alone] > :not(.msui-view-view-split-top) {
  display: none;
}

.msui-view-view-split-divider {
  height: 0;
  margin-inline: calc(-1 * var(--msui-view-pad, 0px));
  border-top: 1px solid var(--msui-shell-line, var(--msui-line));
  cursor: row-resize;
  touch-action: none;
  flex: none;
  position: relative;

  &:before {
    content: "";
    inset-inline: 0;
    top: calc(-1 * var(--msui-space-1) - 1px);
    height: calc(2 * var(--msui-space-1));
    position: absolute;
  }

  &:hover:before, &:focus-visible:before, &[data-dragging]:before {
    background: color-mix(in oklab, var(--msui-accent) 40%, transparent);
  }

  &:focus-visible {
    outline: none;
  }

  & + .msui-view-view-split-bottom {
    padding-top: var(--msui-space-2);
  }
}
}
`);
