/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from rail.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'caption': 'msui-shell-rail-caption',
  'corner': 'msui-shell-rail-corner',
  'foot': 'msui-shell-rail-foot',
  'rail': 'msui-shell-rail-rail',
  'section': 'msui-shell-rail-section',
} as const;

defineStyles('shell/rail.module.css', `@layer msui.components {
.msui-shell-rail-corner {
  top: calc(var(--msui-shell-free-top) + var(--msui-surface-pad));
  right: calc(var(--msui-shell-free-right) + var(--msui-surface-pad));
  z-index: 1;
  gap: var(--msui-space-1);
  display: flex;
  position: absolute;
}

.msui-shell-rail-rail {
  width: var(--msui-shell-rail);
  min-height: 0;
  padding: var(--msui-surface-pad);
  background: var(--msui-surface);
  box-shadow: inset 1px 0 0 var(--msui-shell-line);
  flex-direction: column;
  flex: none;
  align-items: stretch;
  display: flex;
  position: relative;
}

.msui-shell-rail-section {
  flex-direction: column;
  gap: 0;
  display: flex;
  position: relative;

  & + & {
    margin-top: var(--msui-space-1);
    padding-top: var(--msui-space-1);

    &:before {
      content: "";
      top: 0;
      left: var(--msui-space-1);
      right: var(--msui-space-1);
      background: var(--msui-shell-line);
      height: 1px;
      position: absolute;
    }
  }
}

.msui-shell-rail-foot > .msui-shell-rail-section + .msui-shell-rail-section {
  margin-top: 0;
  padding-top: 0;

  &:before {
    content: none;
  }
}

.msui-shell-rail-foot {
  padding-top: var(--msui-space-1);
  flex-direction: column;
  margin-top: auto;
  display: flex;
}

.msui-shell-rail-caption {
  color: var(--msui-text-subtle);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-shell-caption);

  &[data-key-hint]:before {
    content: attr(data-key-hint);
  }

  &[hidden] {
    display: none;
  }
}
}
`);
