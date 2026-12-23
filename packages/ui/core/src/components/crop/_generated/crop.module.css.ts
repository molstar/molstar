/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from crop.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'box': 'msui-crop-box',
  'crop': 'msui-crop-crop',
  'frame': 'msui-crop-frame',
  'handle': 'msui-crop-handle',
} as const;

defineStyles('components/crop/crop.module.css', `@layer msui.components {
.msui-crop-crop {
  cursor: crosshair;
  touch-action: none;
  -webkit-user-select: none;
  user-select: none;
  -webkit-tap-highlight-color: transparent;
  position: relative;

  &:focus-visible {
    outline: none;
  }

  &:focus-visible > .msui-crop-frame {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }
}

.msui-crop-frame {
  pointer-events: none;
  position: absolute;
  inset: 0;
  overflow: hidden;
}

.msui-crop-box {
  border: 1px dashed var(--msui-text);
  box-shadow: 0 0 0 100vmax color-mix(in oklab, var(--msui-bg), transparent 45%);
  cursor: move;
  pointer-events: auto;
  position: absolute;
}

.msui-crop-handle {
  box-sizing: border-box;
  width: var(--msui-space-2);
  height: var(--msui-space-2);
  border: 1px solid var(--msui-text);
  background: var(--msui-surface);
  position: absolute;

  &:after {
    content: "";
    inset: calc(-1 * var(--msui-space-2));
    position: absolute;
  }

  &[data-crop-handle*="n"] {
    top: 0;

    &:after {
      top: calc(-1 * var(--msui-space-4));
      bottom: 0;
    }
  }

  &[data-crop-handle*="s"] {
    bottom: 0;

    &:after {
      top: 0;
      bottom: calc(-1 * var(--msui-space-4));
    }
  }

  &[data-crop-handle*="w"] {
    left: 0;

    &:after {
      left: calc(-1 * var(--msui-space-4));
      right: 0;
    }
  }

  &[data-crop-handle*="e"] {
    right: 0;

    &:after {
      left: 0;
      right: calc(-1 * var(--msui-space-4));
    }
  }

  &[data-crop-handle="n"], &[data-crop-handle="s"] {
    left: calc(50% - var(--msui-space-2) / 2);
    cursor: ns-resize;
  }

  &[data-crop-handle="e"], &[data-crop-handle="w"] {
    top: calc(50% - var(--msui-space-2) / 2);
    cursor: ew-resize;
  }

  &[data-crop-handle="ne"], &[data-crop-handle="sw"] {
    cursor: nesw-resize;
  }

  &[data-crop-handle="nw"], &[data-crop-handle="se"] {
    cursor: nwse-resize;
  }
}
}
`);
