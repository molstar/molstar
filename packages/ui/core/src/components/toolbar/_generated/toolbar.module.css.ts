/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from toolbar.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'badge': 'msui-toolbar-badge',
  'button': 'msui-toolbar-button',
  'caption': 'msui-toolbar-caption',
  'count': 'msui-toolbar-count',
  'face': 'msui-toolbar-face',
  'glyph': 'msui-toolbar-glyph',
  'group': 'msui-toolbar-group',
  'mark': 'msui-toolbar-mark',
  'menuRoot': 'msui-toolbar-menuRoot',
  'toolbar': 'msui-toolbar-toolbar',
} as const;

defineStyles('components/toolbar/toolbar.module.css', `@layer msui.components {
.msui-toolbar-toolbar {
  align-items: flex-start;
  gap: var(--msui-space-2);
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  flex-direction: row;
  display: flex;

  &[data-orientation="vertical"] {
    flex-direction: column;
    align-items: stretch;
    width: max-content;
  }
}

.msui-toolbar-group {
  --msui-icon-size: var(--msui-icon);
  padding: var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface);
  box-shadow: var(--msui-surface-edge);
  flex-direction: row;
  align-items: center;
  display: flex;

  [data-orientation="vertical"] > & {
    flex-direction: column;
    align-items: stretch;
  }

  [data-elevated] > & {
    background: var(--msui-surface-raised);
    box-shadow: var(--msui-float);
  }

  &:not(:has( > .msui-toolbar-button:not([hidden]))) {
    display: none;
  }
}

.msui-toolbar-toolbar[data-grouping="separators"] {
  padding: var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface);
  box-shadow: var(--msui-surface-edge);
  gap: 0;

  &[data-elevated] {
    background: var(--msui-surface-raised);
    box-shadow: var(--msui-float);
  }

  & > .msui-toolbar-group {
    box-shadow: none;
    background: none;
    border-radius: 0;
    padding: 0;
  }

  & > .msui-toolbar-group:has( > .msui-toolbar-button:not([hidden])) ~ .msui-toolbar-group:before {
    content: "";
    width: 1px;
    height: var(--msui-icon);
    margin-inline: var(--msui-space-1);
    background: var(--msui-line-strong);
    flex: none;
    align-self: center;
  }

  &[data-orientation="vertical"] > .msui-toolbar-group:has( > .msui-toolbar-button:not([hidden])) ~ .msui-toolbar-group:before {
    width: var(--msui-icon);
    height: 1px;
    margin: var(--msui-space-1) 0;
  }
}

.msui-toolbar-button {
  justify-content: center;
  align-items: center;
  gap: var(--msui-space-1);
  min-width: var(--msui-header);
  height: var(--msui-header);
  border-radius: var(--msui-radius-md);
  color: var(--msui-text-muted);
  white-space: nowrap;
  transition: background var(--msui-motion-fast) var(--msui-ease),
    color var(--msui-motion-fast) var(--msui-ease);
  flex: none;
  padding: 0;
  display: inline-flex;
  position: relative;

  &:hover:not([aria-disabled="true"]), &[aria-expanded="true"] {
    background: var(--msui-control-hover);
    color: var(--msui-text);
  }

  &:active:not([aria-disabled="true"]) {
    background: var(--msui-control-active);
  }

  &[aria-pressed="true"] {
    background: var(--msui-control-active);
    box-shadow: inset 0 0 0 1px var(--msui-selected-edge);
    color: var(--msui-accent-strong);
  }

  &[aria-disabled="true"] {
    color: var(--msui-text-subtle);
    cursor: default;
    opacity: .4;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: -2px;
  }

  &[hidden] {
    display: none;
  }
}

[data-captions="beside"] .msui-toolbar-button[data-captioned] {
  padding-inline: var(--msui-space-2);

  &[data-badged] {
    gap: var(--msui-space-2);
  }
}

[data-captions="below"] .msui-toolbar-button[data-captioned] {
  height: calc(var(--msui-header) + var(--msui-space-2));
  padding: var(--msui-space-1);
  flex-direction: column;
  gap: 0;
}

.msui-toolbar-face {
  display: inline-flex;
  position: relative;
}

.msui-toolbar-glyph {
  display: inline-flex;

  .msui-toolbar-button[data-badged] & {
    translate: calc((var(--msui-header) - 8 * var(--msui-unit)) / 2)
      calc((var(--msui-header) - 8 * var(--msui-unit)) / 2);
  }
}

.msui-toolbar-caption {
  min-width: 0;
  max-width: calc(60 * var(--msui-unit));
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  font-variant-numeric: tabular-nums;
  white-space: nowrap;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;

  &[hidden] {
    display: none;
  }

  &[data-key-hint]:before {
    content: attr(data-key-hint);
  }
}

.msui-toolbar-toolbar .msui-toolbar-button[data-caption-whole] {
  height: auto;
  min-height: var(--msui-header);
  white-space: normal;
  flex: 0 auto;
}

.msui-toolbar-button[data-caption-whole] > .msui-toolbar-caption {
  white-space: normal;
  overflow-wrap: anywhere;
  text-align: start;
  max-width: none;
  animation: none;
  mask-image: none;
}

.msui-toolbar-toolbar:has(.msui-toolbar-button[data-caption-whole]), .msui-toolbar-group:has( > .msui-toolbar-button[data-caption-whole]) {
  flex-shrink: 1;
  min-width: 0;
}

.msui-toolbar-mark {
  right: var(--msui-space-1);
  bottom: var(--msui-space-1);
  border-top: var(--msui-space-1) solid transparent;
  border-right: var(--msui-space-1) solid currentColor;
  opacity: .5;
  position: absolute;

  &:before {
    content: "";
    right: calc(-1 * var(--msui-space-1));
    bottom: calc(-1 * var(--msui-space-1));
    width: var(--msui-space-3);
    height: var(--msui-space-3);
    position: absolute;
  }
}

.msui-toolbar-badge {
  --msui-icon-size: var(--msui-icon-sm);
  right: calc((var(--msui-icon) - var(--msui-header)) / 2 + 2px);
  bottom: calc((var(--msui-icon) - var(--msui-header)) / 2 + 2px);
  display: inline-flex;
  position: absolute;

  &:empty {
    display: none;
  }
}

[data-captions="below"] .msui-toolbar-button[data-captioned] .msui-toolbar-badge {
  top: calc(-1 * var(--msui-space-1));
  bottom: auto;
}

.msui-toolbar-count {
  top: calc(2px - var(--msui-surface-pad));
  right: calc(2px - var(--msui-surface-pad));
  min-width: calc(3.5 * var(--msui-unit));
  height: calc(3.5 * var(--msui-unit));
  padding-inline: calc(var(--msui-space-1) - 1px);
  border-radius: calc(1.75 * var(--msui-unit));
  background: var(--msui-accent);
  color: var(--msui-on-accent);
  font-size: 10px;
  font-weight: var(--msui-weight-strong);
  line-height: calc(3.5 * var(--msui-unit));
  text-align: center;
  font-variant-numeric: tabular-nums;
  pointer-events: none;
  position: absolute;

  &[hidden] {
    display: none;
  }
}

.msui-toolbar-menuRoot {
  display: grid;
}
}
`);
