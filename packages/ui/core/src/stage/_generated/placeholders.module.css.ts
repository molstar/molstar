/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from placeholders.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'band': 'msui-stage-placeholders-band',
  'boxes': 'msui-stage-placeholders-boxes',
  'canvas': 'msui-stage-placeholders-canvas',
  'cells': 'msui-stage-placeholders-cells',
  'column': 'msui-stage-placeholders-column',
  'letters': 'msui-stage-placeholders-letters',
  'ruler': 'msui-stage-placeholders-ruler',
  'scene': 'msui-stage-placeholders-scene',
  'selection': 'msui-stage-placeholders-selection',
} as const;

defineStyles('stage/placeholders.module.css', `@layer msui.components {
.msui-stage-placeholders-canvas {
  position: absolute;
  inset: 0;
}

.msui-stage-placeholders-scene {
  width: 100%;
  height: 100%;
  display: block;
}

.msui-stage-placeholders-band {
  padding: var(--msui-space-1) var(--msui-space-2) 0;
  scrollbar-width: thin;
  overflow: auto hidden;
}

.msui-stage-placeholders-cells {
  font-family: var(--msui-font-mono);
  font-size: var(--msui-text-xs);
  display: block;
}

.msui-stage-placeholders-ruler {
  fill: var(--msui-text-subtle);
  stroke: var(--msui-line-strong);
  text-anchor: middle;

  & text {
    stroke: none;
  }
}

.msui-stage-placeholders-boxes rect {
  fill: color-mix(in oklab, var(--msui-text) 8%, transparent);

  &[data-kind="a"] {
    fill: color-mix(in oklab, var(--msui-warning) 22%, transparent);
  }

  &[data-kind="b"] {
    fill: color-mix(in oklab, var(--msui-info) 26%, transparent);
  }

  &[data-kind="c"] {
    fill: color-mix(in oklab, var(--msui-danger) 24%, transparent);
  }

  &[data-kind="d"] {
    fill: color-mix(in oklab, var(--msui-success) 22%, transparent);
  }
}

.msui-stage-placeholders-letters {
  fill: var(--msui-text);
  dominant-baseline: central;
  text-anchor: middle;
  pointer-events: none;
}

.msui-stage-placeholders-selection {
  fill: none;
  stroke: var(--msui-accent);
  stroke-width: 2px;
}

.msui-stage-placeholders-column {
  fill: color-mix(in oklab, var(--msui-text) 12%, transparent);
  pointer-events: none;
  visibility: hidden;

  &[data-shown] {
    visibility: visible;
  }
}
}
`);
