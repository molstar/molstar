/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from popover.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'body': 'msui-popover-body',
  'popover': 'msui-popover-popover',
  'title': 'msui-popover-title',
} as const;

defineStyles('components/popover/popover.module.css', `@layer msui.components {
.msui-popover-popover {
  width: max-content;
  min-width: min(280px, var(--msui-float-width, 280px));
  max-width: min(340px, var(--msui-float-width, 340px));
  max-height: var(--msui-float-height, 100vh);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  --msui-control: color-mix(in oklab, var(--msui-bg), var(--msui-shade) var(--msui-step-3));
  --msui-control-hover: color-mix(in oklab, var(--msui-bg), var(--msui-shade) var(--msui-step-4));
  box-shadow: var(--msui-overlay);
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  outline: none;
  flex-direction: column;
  display: flex;
  overflow: hidden;

  [data-column] > & {
    width: auto;
    min-width: 0;
    max-width: none;
  }
}

.msui-popover-body {
  padding: var(--msui-space-1) var(--msui-surface-pad) var(--msui-space-2);
  align-content: start;
  display: grid;

  [data-column] & {
    padding-inline: var(--msui-view-pad, var(--msui-surface-pad));
  }
}

.msui-popover-title {
  height: var(--msui-header);
  padding-inline: var(--msui-inner);
  font-weight: var(--msui-weight-strong);
  color: var(--msui-text);
  align-items: center;
  display: flex;
}
}
`);
