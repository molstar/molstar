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

  &[aria-busy="true"] {
    background: color-mix(in oklab, var(--msui-text-muted), var(--msui-control-active) 55%);
  }

  &[aria-disabled="true"] {
    opacity: .5;
    cursor: default;
  }

  &[data-failed] {
    box-shadow: inset 0 0 0 1px var(--msui-danger);
  }

  &[hidden] {
    display: none;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: 2px;
  }
}

.msui-switch-knob {
  --msui-icon-size: 10px;
  background: var(--msui-bg);
  width: 12px;
  height: 12px;
  color: var(--msui-text);
  transition: transform var(--msui-motion-fast) var(--msui-ease);
  border-radius: 50%;
  place-items: center;
  display: grid;
  position: absolute;
  top: 2px;
  left: 2px;
  box-shadow: 0 1px 1px #0000001f;

  [aria-checked="true"] > & {
    transform: translateX(12px);
  }
}

@media (forced-colors: active) {
  .msui-switch-switch {
    forced-color-adjust: none;
    background: canvas;
    box-shadow: inset 0 0 0 1px buttontext;

    &[aria-checked="true"] {
      background: highlight;
    }

    &[aria-disabled="true"] {
      opacity: 1;
      box-shadow: inset 0 0 0 1px graytext;
    }
  }

  .msui-switch-knob {
    color: canvas;
    background: buttontext;

    [aria-checked="true"] > & {
      color: highlight;
      background: highlighttext;
    }
  }
}
}
`);
