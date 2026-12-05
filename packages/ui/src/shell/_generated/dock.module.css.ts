/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from dock.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'ghost': 'msui-shell-dock-ghost',
  'guide': 'msui-shell-dock-guide',
  'live': 'msui-shell-dock-live',
  'marks': 'msui-shell-dock-marks',
  'outline': 'msui-shell-dock-outline',
  'overlay': 'msui-shell-dock-overlay',
  'pill': 'msui-shell-dock-pill',
  'preview': 'msui-shell-dock-preview',
} as const;

defineStyles('shell/dock.module.css', `@layer msui.components {
.msui-shell-dock-overlay {
  z-index: var(--msui-z-overlay);
  cursor: grabbing;
  user-select: none;
  touch-action: none;
  position: absolute;
  inset: 0;

  &[hidden] {
    display: none;
  }

  &[data-refused] {
    cursor: no-drop;
  }

  &[data-preview] {
    pointer-events: none;
  }
}

.msui-shell-dock-overlay > *, .msui-shell-dock-marks > * {
  box-sizing: border-box;
  position: absolute;
}

.msui-shell-dock-marks {
  pointer-events: none;
  inset: 0;
}

.msui-shell-dock-outline {
  border: 1px dashed color-mix(in srgb, var(--msui-text) 40%, transparent);
  border-radius: var(--msui-radius-md);
}

.msui-shell-dock-guide {
  width: calc(8 * var(--msui-unit));
  height: calc(8 * var(--msui-unit));
  background: var(--msui-surface-raised);
  color: var(--msui-text);
  border: 1px solid var(--msui-line);
  border-radius: var(--msui-radius-sm);
  box-shadow: var(--msui-shadow-float);
  place-items: center;
  display: grid;

  &[hidden] {
    display: none;
  }

  &[data-on] {
    color: var(--msui-accent);
    border-color: var(--msui-accent);
    box-shadow: var(--msui-shadow-float),
      inset 0 0 0 1px var(--msui-accent);
  }

  &[data-refused] {
    opacity: .35;
    filter: grayscale();
    box-shadow: none;
  }
}

.msui-shell-dock-preview {
  background: color-mix(in srgb, var(--msui-accent) 16%, transparent);
  border: 2px solid var(--msui-accent);
  border-radius: var(--msui-radius-md);
  transition: left var(--msui-motion-fast),
    top var(--msui-motion-fast),
    width var(--msui-motion-fast),
    height var(--msui-motion-fast);

  &[hidden] {
    display: none;
  }

  &[data-caret] {
    background: var(--msui-accent);
    border: 0;
    border-radius: 1px;
  }
}

.msui-shell-dock-pill {
  background: var(--msui-accent);
  color: var(--msui-on-accent);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  white-space: nowrap;
  transition: left var(--msui-motion-fast),
    top var(--msui-motion-fast);
  border-radius: 999px;
  padding: 2px 8px;
  transform: translateX(-50%);

  &[hidden] {
    display: none;
  }

  &[data-refused] {
    background: var(--msui-surface-raised);
    color: var(--msui-text-muted);
    border: 1px solid var(--msui-line);
  }

  &[data-anchor="end"] {
    transform: translateX(-100%);
  }

  &[data-anchor="start"] {
    transform: none;
  }
}

.msui-shell-dock-ghost {
  align-items: center;
  gap: var(--msui-space-1);
  padding: var(--msui-space-1) var(--msui-space-2);
  background: var(--msui-surface-raised);
  color: var(--msui-text);
  border-radius: var(--msui-radius-md);
  box-shadow: var(--msui-shadow-float);
  white-space: nowrap;
  transform: translate(calc(var(--msui-dock-x, 0px) + 12px), calc(var(--msui-dock-y, 0px) + 16px));
  display: flex;
  top: 0;
  left: 0;

  &[hidden] {
    display: none;
  }
}

[data-msui-drags] :is([data-rail-button][data-ref], [data-edge-button], [data-msui-view] > header) {
  touch-action: none;
}

[data-msui-drags] [role="tablist"] > [role="tab"][data-ref]:not([data-rail-button]) {
  touch-action: pan-x;
}

[data-msui-dock-moving] {
  translate: var(--msui-dock-wx, 0px) var(--msui-dock-wy, 0px);
}

.msui-shell-dock-live {
  clip-path: inset(50%);
  white-space: nowrap;
  width: 1px;
  height: 1px;
  position: absolute;
  overflow: hidden;
}
}
`);
