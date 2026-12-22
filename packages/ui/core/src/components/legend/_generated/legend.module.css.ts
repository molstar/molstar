/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from legend.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'acting': 'msui-legend-acting',
  'acts': 'msui-legend-acts',
  'bar': 'msui-legend-bar',
  'caption': 'msui-legend-caption',
  'count': 'msui-legend-count',
  'dot': 'msui-legend-dot',
  'ends': 'msui-legend-ends',
  'eye': 'msui-legend-eye',
  'fold': 'msui-legend-fold',
  'hatched': 'msui-legend-hatched',
  'header': 'msui-legend-header',
  'item': 'msui-legend-item',
  'label': 'msui-legend-label',
  'legend': 'msui-legend-legend',
  'line': 'msui-legend-line',
  'mark': 'msui-legend-mark',
  'more': 'msui-legend-more',
  'none': 'msui-legend-none',
  'outline': 'msui-legend-outline',
  'pick': 'msui-legend-pick',
  'ramp': 'msui-legend-ramp',
  'slot': 'msui-legend-slot',
  'swatch': 'msui-legend-swatch',
  'title': 'msui-legend-title',
  'titleText': 'msui-legend-titleText',
} as const;

defineStyles('components/legend/legend.module.css', `@layer msui.components {
.msui-legend-legend {
  gap: var(--msui-space-1);
  min-width: 0;
  color: var(--msui-text);
  font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);
  flex-direction: column;
  display: flex;
}

.msui-legend-acts {
  min-inline-size: var(--msui-legend-min, 180px);
  max-inline-size: var(--msui-legend-max, 240px);
  max-block-size: var(--msui-legend-max-height, 100%);
  overscroll-behavior: contain;
  box-sizing: content-box;
  padding: var(--msui-space-1);
  margin: calc(-1 * var(--msui-space-1));
  overflow: hidden auto;
}

.msui-legend-title {
  color: var(--msui-text-muted);
  font: inherit;
  font-weight: var(--msui-weight-strong);
  text-align: start;
  cursor: pointer;
  pointer-events: auto;
  align-self: start;
  align-items: center;
  gap: var(--msui-space-1);
  background: none;
  border: 0;
  min-width: 0;
  max-width: 100%;
  padding: 0;
  display: inline-flex;
}

.msui-legend-titleText {
  text-overflow: ellipsis;
  white-space: nowrap;
  min-width: 0;
  overflow: hidden;
}

.msui-legend-fold {
  --msui-icon-size: var(--msui-icon-sm);
  color: var(--msui-text-subtle);
  transition: transform var(--msui-motion-fast) var(--msui-ease);
  flex: none;

  [aria-expanded="true"] > & {
    transform: rotate(90deg);
  }
}

.msui-legend-item {
  grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr);
  column-gap: var(--msui-icon-gap);
  align-items: center;
  min-width: 0;
  display: grid;
}

.msui-legend-slot {
  width: var(--msui-icon-slot);
  height: var(--msui-icon);
  place-items: center;
  display: grid;
}

.msui-legend-label {
  white-space: nowrap;
  min-width: 0;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;
}

.msui-legend-count {
  color: var(--msui-text-muted);
  font-variant-numeric: tabular-nums;
  white-space: nowrap;
  justify-self: end;
}

.msui-legend-item[data-counted] {
  grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr) auto;
}

.msui-legend-header {
  min-width: 0;
  color: var(--msui-text-muted);
  pointer-events: auto;
}

.msui-legend-acting {
  grid-template-columns: var(--msui-icon-slot) minmax(0, 1fr);
  column-gap: var(--msui-icon-gap);
  pointer-events: auto;
  border-radius: var(--msui-radius-sm);
  grid-auto-columns: auto;
  grid-auto-flow: column;
}

.msui-legend-pick {
  color: inherit;
  font: inherit;
  text-align: start;
  cursor: pointer;
  background: none;
  border: 0;
  padding: 0;

  [aria-current="true"] > & {
    color: var(--msui-accent);
    font-weight: var(--msui-weight-strong);
  }
}

.msui-legend-more.msui-button-button, .msui-legend-eye:not([data-row-state]) {
  opacity: 0;
  transition: opacity var(--msui-motion-fast) var(--msui-ease);

  .msui-legend-acting:is(:hover, :focus-within, :focus-visible) > &, &[aria-expanded="true"], &:focus-visible {
    opacity: 1;
  }

  @media (hover: none), (pointer: coarse) {
    opacity: 1;
  }
}

.msui-legend-eye {
  &.msui-button-button[data-row-state] {
    color: var(--msui-text-muted);
  }
}

.msui-legend-mark {
  background: var(--msui-legend-color, transparent);
}

.msui-legend-acting[data-legend-hidden] > :is(.msui-legend-slot, .msui-legend-label) {
  color: var(--msui-text-muted);
}

.msui-legend-acting[data-legend-hidden] .msui-legend-mark {
  --msui-legend-color: var(--msui-text-muted);
}

.msui-legend-swatch {
  border-radius: var(--msui-radius-sm);
  width: 12px;
  height: 12px;
}

.msui-legend-dot {
  border-radius: 50%;
  width: 8px;
  height: 8px;
}

.msui-legend-line {
  width: var(--msui-icon);
  border-radius: var(--msui-radius-sm);
  height: 4px;
}

.msui-legend-none {
  background: color-mix(in oklab, currentColor, transparent 85%);
}

.msui-legend-outline {
  border-radius: var(--msui-radius-sm);
  width: 12px;
  height: 12px;
  box-shadow: inset 0 0 0 2px var(--msui-legend-color, color-mix(in oklab, currentColor, transparent 60%));
  background: none;
}

.msui-legend-hatched {
  --msui-legend-ink: var(--msui-legend-color, color-mix(in oklab, currentColor, transparent 40%));
  border-radius: var(--msui-radius-sm);
  background: repeating-linear-gradient(-45deg, var(--msui-legend-ink) 0 2px, transparent 2px 4px);
  width: 12px;
  height: 12px;
  box-shadow: inset 0 0 0 1px var(--msui-legend-ink);
}

.msui-legend-ramp {
  gap: var(--msui-space-1);
  flex-direction: column;
  display: flex;
}

.msui-legend-caption {
  color: var(--msui-text-muted);
}

.msui-legend-bar {
  border-radius: var(--msui-radius-sm);
  height: 8px;
  display: block;
}

.msui-legend-ends {
  justify-content: space-between;
  gap: var(--msui-space-3);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  font-variant-numeric: tabular-nums;
  display: flex;
}
}
`);
