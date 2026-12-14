/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from breadcrumb.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'breadcrumb': 'msui-breadcrumb-breadcrumb',
  'more': 'msui-breadcrumb-more',
  'sep': 'msui-breadcrumb-sep',
  'step': 'msui-breadcrumb-step',
  'text': 'msui-breadcrumb-text',
} as const;

defineStyles('components/breadcrumb/breadcrumb.module.css', `@layer msui.components {
.msui-breadcrumb-breadcrumb {
  --msui-icon-size: var(--msui-icon-sm);
  white-space: nowrap;
  flex-wrap: nowrap;
  flex: auto;
  align-items: center;
  min-width: 0;
  max-width: 100%;
  display: flex;
  overflow: clip;
}

.msui-breadcrumb-step {
  height: var(--msui-button-height, var(--msui-row));
  padding: 0 var(--msui-space-1);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text-muted);
  font: inherit;
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  cursor: pointer;
  background: none;
  border: 0;
  flex: none;
  align-items: center;
  display: inline-flex;

  &:hover {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }

  &[aria-current] {
    color: var(--msui-text);
  }
}

.msui-breadcrumb-step:last-child {
  flex: 0 auto;
  min-width: 0;
}

.msui-breadcrumb-more {
  flex: none;
}

.msui-breadcrumb-text {
  text-overflow: ellipsis;
  min-width: 0;
  overflow: hidden;
}

.msui-breadcrumb-sep {
  color: var(--msui-text-subtle);
  flex: none;
  align-items: center;
  display: inline-flex;
}
}
`);
