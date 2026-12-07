/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from title.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'step': 'msui-context-menu-title-step',
  'swatch': 'msui-context-menu-title-swatch',
  'title': 'msui-context-menu-title-title',
  'titleText': 'msui-context-menu-title-titleText',
} as const;

defineStyles('components/context-menu/title.module.css', `@layer msui.components {
.msui-context-menu-title-title {
  align-items: center;
  gap: var(--msui-space-1);
  max-width: 280px;
  padding: var(--msui-space-1) var(--msui-inner);
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  white-space: nowrap;
  display: flex;
}

.msui-context-menu-title-titleText {
  text-overflow: ellipsis;
  flex: 1;
  overflow: hidden;
}

.msui-context-menu-title-step {
  --msui-icon-size: var(--msui-icon-sm);
  width: var(--msui-icon-slot);
  height: var(--msui-icon-slot);
  border-radius: var(--msui-radius-sm);
  color: var(--msui-text-muted);
  flex: none;
  justify-content: center;
  align-items: center;
  display: inline-flex;

  &:hover, &:focus-visible {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-context-menu-title-swatch {
  width: var(--msui-icon-sm);
  height: var(--msui-icon-sm);
  border-radius: var(--msui-radius-sm);
  box-shadow: inset 0 0 0 1px var(--msui-line);
}
}
`);
