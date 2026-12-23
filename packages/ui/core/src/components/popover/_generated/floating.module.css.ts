/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from floating.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'floating': 'msui-popover-floating-floating',
} as const;

defineStyles('components/popover/floating.module.css', `@layer msui.components {
.msui-popover-floating-floating {
  color: inherit;
  width: max-content;
  max-width: var(--msui-float-width);
  --msui-rise-x: 0px;
  --msui-rise-y: 0px;
  --msui-floating-room: 100vh;
  animation: msui-float-in var(--msui-motion-fast) var(--msui-ease);
  background: none;
  border: 0;
  margin: 0;
  padding: 0;
  position: fixed;
  inset: 0 auto auto 0;
  overflow: visible;

  &:has( > [role="dialog"]) {
    animation: msui-float-in var(--msui-enter);
  }

  &[data-side="below"] {
    --msui-rise-y: calc(-1 * var(--msui-rise));
  }

  &[data-side="above"] {
    --msui-rise-y: var(--msui-rise);
  }

  &[data-side="right"] {
    --msui-rise-x: calc(-1 * var(--msui-rise));
  }

  &[data-side="left"] {
    --msui-rise-x: var(--msui-rise);
  }
}
}
`);
