/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from file-drop.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'drop': 'msui-file-drop-drop',
  'dropFormats': 'msui-file-drop-dropFormats',
  'dropText': 'msui-file-drop-dropText',
} as const;

defineStyles('components/file-drop/file-drop.module.css', `@layer msui.components {
.msui-file-drop-drop {
  inset: var(--msui-space-2);
  z-index: var(--msui-z-overlay);
  border: 2px dashed var(--msui-accent);
  border-radius: var(--msui-radius-lg);
  background: color-mix(in oklab, var(--msui-bg) 80%, transparent);
  color: var(--msui-text);
  font-size: var(--msui-text-md);
  font-weight: var(--msui-weight-strong);
  pointer-events: none;
  place-items: center;
  display: grid;
  position: absolute;
}

.msui-file-drop-dropText {
  gap: var(--msui-space-1);
  text-align: center;
  justify-items: center;
  display: grid;
}

.msui-file-drop-dropFormats {
  color: var(--msui-text-muted);
  font-size: var(--msui-text-sm);
  font-weight: var(--msui-weight-regular);
}
}
`);
