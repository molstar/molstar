/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from placeholders.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'band': 'msui-_stories-placeholders-band',
  'boxes': 'msui-_stories-placeholders-boxes',
  'canvas': 'msui-_stories-placeholders-canvas',
  'cells': 'msui-_stories-placeholders-cells',
  'column': 'msui-_stories-placeholders-column',
  'letters': 'msui-_stories-placeholders-letters',
  'ruler': 'msui-_stories-placeholders-ruler',
  'scene': 'msui-_stories-placeholders-scene',
  'selection': 'msui-_stories-placeholders-selection',
} as const;

defineStyles('stage/_stories/placeholders.module.css', `@layer msui.components {
.msui-_stories-placeholders-canvas {
  position: absolute;
  inset: 0;
}

.msui-_stories-placeholders-scene {
  width: 100%;
  height: 100%;
  display: block;
}

.msui-_stories-placeholders-band {
  padding: var(--msui-space-1) var(--msui-space-2) 0;
  scrollbar-width: thin;
  overflow: auto hidden;
}

.msui-_stories-placeholders-cells {
  font-family: var(--msui-font-mono);
  font-size: var(--msui-text-xs);
  display: block;
}

.msui-_stories-placeholders-ruler {
  fill: var(--msui-text-subtle);
  stroke: var(--msui-line-strong);
  text-anchor: middle;

  & text {
    stroke: none;
  }
}

.msui-_stories-placeholders-boxes rect {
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

.msui-_stories-placeholders-letters {
  fill: var(--msui-text);
  dominant-baseline: central;
  text-anchor: middle;
  pointer-events: none;
}

.msui-_stories-placeholders-selection {
  fill: none;
  stroke: var(--msui-accent);
  stroke-width: 2px;
}

.msui-_stories-placeholders-column {
  fill: color-mix(in oklab, var(--msui-text) 12%, transparent);
  pointer-events: none;
  visibility: hidden;

  &[data-shown] {
    visibility: visible;
  }
}
}
`);
