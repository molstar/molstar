/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from scrubber.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'range': 'msui-playback-scrubber-range',
} as const;

defineStyles('components/playback/scrubber.module.css', `@layer msui.components {
.msui-playback-scrubber-range {
  min-width: 40px;
  height: var(--msui-icon);
  margin: 0 var(--msui-space-2);
  -webkit-appearance: none;
  appearance: none;
  cursor: pointer;
  background: none;
  flex: 96px;

  &::-webkit-slider-runnable-track {
    background: linear-gradient(to right,
      var(--msui-text-muted) var(--msui-progress, 0%),
      var(--msui-line-strong) var(--msui-progress, 0%));
    border-radius: 1px;
    height: 2px;
  }

  &::-webkit-slider-thumb {
    background: var(--msui-text);
    -webkit-appearance: none;
    appearance: none;
    border-radius: 50%;
    width: 10px;
    height: 10px;
    margin-top: -4px;
  }

  &::-moz-range-track {
    background: var(--msui-line-strong);
    border-radius: 1px;
    height: 2px;
  }

  &::-moz-range-progress {
    background: var(--msui-text-muted);
    border-radius: 1px;
    height: 2px;
  }

  &::-moz-range-thumb {
    background: var(--msui-text);
    border: 0;
    border-radius: 50%;
    width: 10px;
    height: 10px;
  }

  &:focus-visible {
    outline: 2px solid var(--msui-focus);
    outline-offset: 2px;
    border-radius: var(--msui-radius-sm);
  }

  &:disabled {
    cursor: default;
    opacity: .5;
  }
}
}
`);
