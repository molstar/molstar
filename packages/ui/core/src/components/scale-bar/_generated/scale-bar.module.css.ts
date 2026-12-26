/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from scale-bar.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'bar': 'msui-scale-bar-bar',
  'line': 'msui-scale-bar-line',
  'scaleBar': 'msui-scale-bar-scaleBar',
} as const;

defineStyles('components/scale-bar/scale-bar.module.css', `@layer msui.components {
.msui-scale-bar-scaleBar {
  min-inline-size: 0;
  max-inline-size: 100%;
  color: var(--msui-text);
  font-size: var(--msui-text-sm);
  font-variant-numeric: tabular-nums;
  line-height: var(--msui-leading-sm);
  white-space: nowrap;
  pointer-events: none;
  justify-content: center;
  align-items: center;
  display: flex;

  &[data-align="start"] {
    justify-content: flex-start;
  }

  &[data-align="end"] {
    justify-content: flex-end;
  }

  &[hidden] {
    display: none;
  }
}

.msui-scale-bar-bar {
  --halo: var(--msui-scale-bar-edge, transparent);
  text-shadow: 1px 0 1px var(--halo),
    -1px 0 1px var(--halo),
    0 1px 1px var(--halo),
    0 -1px 1px var(--halo),
    0 0 3px var(--halo),
    0 0 4px var(--halo),
    0 0 6px var(--halo);
  justify-items: center;
  display: grid;

  &[hidden] {
    display: none;
  }
}

.msui-scale-bar-line {
  box-sizing: border-box;
  block-size: 5px;
  filter: drop-shadow(1px 1px 0 var(--halo)) drop-shadow(-1px -1px 0 var(--halo)) drop-shadow(0 0 2px var(--halo));
  border: 1px solid;
  border-top-width: 0;
}
}
`);
