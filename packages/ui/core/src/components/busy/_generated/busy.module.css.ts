/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from busy.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'busy': 'msui-busy-busy',
  'busyCard': 'msui-busy-busyCard',
  'busyPlace': 'msui-busy-busyPlace',
  'busyRow': 'msui-busy-busyRow',
  'progress': 'msui-busy-progress',
} as const;

defineStyles('components/busy/busy.module.css', `@layer msui.components {
.msui-busy-busy {
  z-index: var(--msui-z-dialog);
  will-change: transform;
  background: var(--msui-scrim);
  place-items: center;
  display: grid;
  position: absolute;
  inset: 0;
}

.msui-busy-busyPlace {
  place-items: center;
  display: grid;
  position: absolute;
  inset: 0;
}

.msui-busy-busyCard {
  gap: var(--msui-space-2);
  width: min(320px, calc(100% - 2 * var(--msui-space-4)));
  padding: var(--msui-space-3) var(--msui-inset);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-edge), var(--msui-shadow-overlay);
  display: grid;
}

.msui-busy-busyRow {
  align-items: center;
  gap: var(--msui-space-2);
  display: flex;
}

.msui-busy-progress {
  height: var(--msui-space-1);
  border-radius: var(--msui-radius-sm);
  background: var(--msui-control);
  overflow: hidden;

  & > span {
    background: var(--msui-accent);
    block-size: 100%;
    max-inline-size: 100%;
    transition: width var(--msui-motion-fast) var(--msui-ease);
    margin-inline-end: auto;
    display: block;
  }

  &[data-indeterminate] > span {
    background: linear-gradient(to right, transparent 35%, var(--msui-accent) 35% 65%, transparent 65%) 100% 0 / 300% 100%
      no-repeat;
    animation: msui-busy-indeterminate 1.2s var(--msui-ease-in-out) infinite;
    transition: none;
    inline-size: 100% !important;
  }

  &[data-indeterminate]:dir(rtl) > span {
    animation-direction: reverse;
  }
}

@keyframes msui-busy-indeterminate {
  from {
    background-position-x: 100%;
  }

  to {
    background-position-x: 0%;
  }
}
}
`);
