/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from meter.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'fill': 'msui-meter-fill',
  'label': 'msui-meter-label',
  'meter': 'msui-meter-meter',
  'track': 'msui-meter-track',
  'value': 'msui-meter-value',
} as const;

defineStyles('components/meter/meter.module.css', `@layer msui.components {
.msui-meter-meter {
  grid-template-columns: auto minmax(var(--msui-space-6), 1fr) auto;
  align-items: center;
  column-gap: var(--msui-space-2);
  min-width: 0;
  height: var(--msui-row);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  display: grid;
}

.msui-meter-label {
  color: var(--msui-text-muted);
  white-space: nowrap;
}

.msui-meter-track {
  height: var(--msui-unit);
  border-radius: var(--msui-unit);
  background: var(--msui-surface-sunken);
  display: block;
  overflow: hidden;
}

.msui-meter-fill {
  background: var(--msui-accent);
  height: 100%;
  display: block;
}

.msui-meter-value {
  color: var(--msui-text);
  font-variant-numeric: tabular-nums;
  white-space: nowrap;
}
}
`);
