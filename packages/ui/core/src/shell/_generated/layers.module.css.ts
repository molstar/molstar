/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from layers.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'card': 'msui-shell-layers-card',
  'cardSlot': 'msui-shell-layers-cardSlot',
  'modal': 'msui-shell-layers-modal',
  'page': 'msui-shell-layers-page',
  'scrim': 'msui-shell-layers-scrim',
} as const;

defineStyles('shell/layers.module.css', `@layer msui.components {
.msui-shell-layers-cardSlot {
  display: contents;
}

.msui-shell-layers-card {
  z-index: 4;
  width: var(--msui-shell-card, 340px);
  background: var(--msui-surface);
  max-width: 100%;
  box-shadow: inset 1px 0 0 var(--msui-shell-line);
  pointer-events: auto;
  display: flex;
  position: absolute;
  top: 0;
  bottom: 0;
  right: 0;
}

.msui-shell-layers-page {
  inset: var(--msui-shell-free-top) var(--msui-shell-free-right) var(--msui-shell-free-bottom)
    var(--msui-shell-free-left);
  z-index: 4;
  background: var(--msui-surface);
  display: flex;
  position: absolute;
}

.msui-shell-layers-scrim {
  z-index: var(--msui-z-dialog);
  padding: var(--msui-space-6);
  background: var(--msui-scrim);
  place-items: center;
  display: grid;
  position: absolute;
  inset: 0;
}

.msui-shell-layers-modal {
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface);
  width: min(480px, 100%);
  max-height: 100%;
  box-shadow: var(--msui-edge), var(--msui-shadow-overlay);
  display: flex;
  overflow: hidden;
}
}
`);
