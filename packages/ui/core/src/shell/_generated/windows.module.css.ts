/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from windows.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'grip': 'msui-shell-windows-grip',
  'hint': 'msui-shell-windows-hint',
  'layer': 'msui-shell-windows-layer',
  'maximized': 'msui-shell-windows-maximized',
  'window': 'msui-shell-windows-window',
} as const;

defineStyles('shell/windows.module.css', `@layer msui.components {
.msui-shell-windows-layer {
  z-index: 3;
  pointer-events: none;
  position: absolute;
  inset: 0;
}

[data-msui-shell][data-expanded] .msui-shell-windows-layer {
  display: none;
}

.msui-shell-windows-maximized {
  inset: var(--msui-shell-free-top) var(--msui-shell-free-right) var(--msui-shell-free-bottom)
    var(--msui-shell-free-left);
  z-index: 3;
  background: var(--msui-surface);
  display: flex;
  position: absolute;
}

.msui-shell-windows-window {
  flex-direction: column;
  display: flex;
  position: absolute;
  overflow: hidden;

  & header {
    cursor: grab;
    touch-action: none;
  }

  &[data-enter] {
    --msui-rise-y: var(--msui-rise);
    animation: msui-float-in var(--msui-enter);
  }

  &[hidden] {
    display: none;
  }

  &[data-adjusting] {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-shell-windows-hint {
  inset-inline: var(--msui-space-2);
  bottom: var(--msui-space-2);
  z-index: 1;
  padding: var(--msui-space-1) var(--msui-space-2);
  border-radius: var(--msui-radius-sm);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-edge);
  font-size: var(--msui-text-sm);
  color: var(--msui-text-muted);
  text-align: center;
  pointer-events: none;
  position: absolute;

  &:empty {
    display: none;
  }
}

.msui-shell-windows-grip {
  z-index: 1;
  touch-action: none;
  position: absolute;

  &[data-edge="right"] {
    top: 0;
    right: 0;
    bottom: var(--msui-space-3);
    width: var(--msui-space-1);
    cursor: ew-resize;
  }

  &[data-edge="bottom"] {
    left: 0;
    right: var(--msui-space-3);
    height: var(--msui-space-1);
    cursor: ns-resize;
    bottom: 0;
  }

  &[data-edge="corner"] {
    width: var(--msui-space-3);
    height: var(--msui-space-3);
    cursor: nwse-resize;
    bottom: 0;
    right: 0;
  }
}
}
`);
