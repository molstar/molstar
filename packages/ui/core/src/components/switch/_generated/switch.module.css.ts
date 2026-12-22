/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from switch.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'knob': 'msui-switch-knob',
  'switch': 'msui-switch-switch',
} as const;

defineStyles('components/switch/switch.module.css', `@layer msui.components {
.msui-switch-switch {
  width: 28px;
  height: 16px;
  background: var(--msui-control-active);
  box-shadow: inset 0 0 0 1px var(--msui-field-edge);
  border-radius: 8px;
  flex: none;
  margin-inline-start: var(--msui-control-inset);
  position: relative;

  &[aria-checked="true"] {
    background: var(--msui-text-muted);
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: 2px;
  }
}

.msui-switch-knob {
  background: var(--msui-bg);
  width: 12px;
  height: 12px;
  transition: transform var(--msui-motion-fast) var(--msui-ease);
  border-radius: 50%;
  position: absolute;
  top: 2px;
  left: 2px;
  box-shadow: 0 1px 1px #0000001f;

  [aria-checked="true"] > & {
    transform: translateX(12px);
  }
}
}
`);
