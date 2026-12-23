/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from bands.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'band': 'msui-shell-bands-band',
  'body': 'msui-shell-bands-body',
  'button': 'msui-shell-bands-button',
  'content': 'msui-shell-bands-content',
  'end': 'msui-shell-bands-end',
  'fade': 'msui-shell-bands-fade',
  'header': 'msui-shell-bands-header',
  'layer': 'msui-shell-bands-layer',
  'resize': 'msui-shell-bands-resize',
  'stack': 'msui-shell-bands-stack',
  'words': 'msui-shell-bands-words',
} as const;

defineStyles('shell/bands.module.css', `@layer msui.components {
.msui-shell-bands-layer {
  z-index: 1;
  pointer-events: none;
  position: absolute;
  inset: 0;
}

.msui-shell-bands-band {
  --msui-band-ground: color-mix(in srgb, var(--msui-stage-color, var(--msui-surface)) 70%, transparent);
  background: var(--msui-band-ground);
  pointer-events: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
  position: absolute;

  &[hidden] {
    display: none;
  }

  &[data-edge="left"], &[data-edge="right"] {
    flex-direction: column;
  }

  &[data-mode="push"] {
    --msui-band-ground: var(--msui-stage-color, var(--msui-surface));
  }

  &[data-mode="push"][data-edge="top"] {
    box-shadow: inset 0 -1px 0 var(--msui-line);
  }

  &[data-mode="push"][data-edge="bottom"] {
    box-shadow: inset 0 1px 0 var(--msui-line);
  }

  &[data-mode="push"][data-edge="left"] {
    box-shadow: inset -1px 0 0 var(--msui-line);
  }

  &[data-mode="push"][data-edge="right"] {
    box-shadow: inset 1px 0 0 var(--msui-line);
  }

  &[data-mode="push"][data-edge][data-bare] {
    box-shadow: none;
  }
}

.msui-shell-bands-body {
  flex: auto;
}

[data-band][data-edge="left"] .msui-shell-bands-content, [data-band][data-edge="right"] .msui-shell-bands-content {
  box-sizing: border-box;
  height: 100%;
}

.msui-shell-bands-band[data-header], .msui-shell-bands-band[data-header][data-mode="push"] {
  --msui-band-ground: var(--msui-surface);
  color: var(--msui-text);
  flex-direction: column;
}

.msui-shell-bands-header {
  align-items: center;
  gap: var(--msui-space-1);
  padding-inline: var(--msui-space-2) var(--msui-space-1);
  font-size: var(--msui-text-sm);
  white-space: nowrap;
  box-shadow: inset 0 -1px 0 var(--msui-line);
  flex: 0 0 28px;
  display: flex;

  & [data-band-subtitle] {
    color: var(--msui-text-muted);
  }

  & > :last-child button.msui-button-button {
    --msui-button-icon: var(--msui-icon-sm);
  }

  & > [data-band-controls], & > :last-child {
    flex: none;
    display: flex;
    overflow: visible;
  }

  & > :last-child {
    margin-inline-start: auto;
  }

  & [aria-expanded="false"] svg {
    rotate: 180deg;
  }
}

.msui-shell-bands-words {
  flex: 0 auto;
}

.msui-shell-bands-end {
  z-index: 2;
  opacity: 0;
  pointer-events: none;
  max-width: 100%;
  transition: opacity var(--msui-motion-fast) var(--msui-ease);
  align-items: center;
  display: flex;
  position: absolute;

  &[data-shown], &:focus-within {
    opacity: 1;
    pointer-events: auto;
  }

  & button {
    --msui-button-icon: var(--msui-icon-sm);
    background: color-mix(in srgb, var(--msui-stage-color, var(--msui-surface)) 60%, transparent);
  }

  & button:hover:not(:disabled) {
    background: color-mix(in srgb, var(--msui-stage-color, var(--msui-surface)) 85%, transparent);
  }

  [data-edge="top"] > & {
    top: 100%;
    right: var(--msui-band-end, 0px);
  }

  [data-edge="bottom"] > & {
    right: var(--msui-band-end, 0px);
    bottom: 100%;
  }

  [data-edge="left"] > & {
    bottom: var(--msui-band-end, 0px);
    flex-direction: column-reverse;
    left: 100%;
  }

  [data-edge="right"] > & {
    right: 100%;
    bottom: var(--msui-band-end, 0px);
    flex-direction: column-reverse;
  }

  &[data-inside] {
    margin-right: var(--msui-band-end, 0px);
    flex: none;
    align-self: flex-start;
    position: static;
  }

  [data-edge="top"] > &[data-inside]:dir(rtl), [data-edge="bottom"] > &[data-inside]:dir(rtl) {
    order: -1;
  }

  [data-edge="left"] > &[data-inside], [data-edge="right"] > &[data-inside] {
    margin: 0 0 var(--msui-band-end, 0px);
  }
}

.msui-shell-bands-stack {
  z-index: 3;
  pointer-events: none;
  max-width: 50%;
  position: absolute;

  &[hidden] {
    display: none;
  }
}

.msui-shell-bands-button.msui-button-button:where(:not([aria-pressed])) {
  background: var(--msui-surface-raised);
  box-shadow: var(--msui-float);
}

.msui-shell-bands-resize {
  z-index: 1;
  touch-action: none;
  position: absolute;

  [data-edge="top"] > & {
    cursor: ns-resize;
    height: 6px;
    bottom: -3px;
    left: 0;
    right: 0;
  }

  [data-edge="bottom"] > & {
    cursor: ns-resize;
    height: 6px;
    top: -3px;
    left: 0;
    right: 0;
  }

  [data-edge="left"] > & {
    cursor: ew-resize;
    width: 6px;
    top: 0;
    bottom: 0;
    right: -3px;
  }

  [data-edge="right"] > & {
    cursor: ew-resize;
    width: 6px;
    top: 0;
    bottom: 0;
    left: -3px;
  }

  &:focus-visible, &[data-dragging] {
    background: var(--msui-accent);
  }
}

.msui-shell-bands-fade {
  --msui-band-fade: var(--msui-stage-band-fade, var(--msui-space-2));
  pointer-events: none;
  position: absolute;

  [data-edge="top"] > & {
    height: var(--msui-band-fade);
    background: linear-gradient(to bottom, var(--msui-band-ground), transparent);
    top: 100%;
    left: 0;
    right: 0;
  }

  [data-edge="bottom"] > & {
    height: var(--msui-band-fade);
    background: linear-gradient(to top, var(--msui-band-ground), transparent);
    bottom: 100%;
    left: 0;
    right: 0;
  }

  [data-edge="left"] > & {
    width: var(--msui-band-fade);
    background: linear-gradient(to right, var(--msui-band-ground), transparent);
    top: 0;
    bottom: 0;
    left: 100%;
  }

  [data-edge="right"] > & {
    width: var(--msui-band-fade);
    background: linear-gradient(to left, var(--msui-band-ground), transparent);
    top: 0;
    bottom: 0;
    right: 100%;
  }
}
}
`);
