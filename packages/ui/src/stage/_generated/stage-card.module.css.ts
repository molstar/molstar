/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from stage-card.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'body': 'msui-stage-stage-card-body',
  'card': 'msui-stage-stage-card-card',
  'content': 'msui-stage-stage-card-content',
  'footer': 'msui-stage-stage-card-footer',
  'header': 'msui-stage-stage-card-header',
  'title': 'msui-stage-stage-card-title',
} as const;

defineStyles('stage/stage-card.module.css', `@layer msui.components {
.msui-stage-stage-card-card {
  box-sizing: border-box;
  width: clamp(calc(55 * var(--msui-unit)), 40cqi, calc(80 * var(--msui-unit)));
  min-height: calc(9 * var(--msui-unit));
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
  color: var(--msui-text);
  white-space: normal;
  grid-template-rows: auto minmax(0, 1fr) auto;
  display: grid;
  overflow: visible;
}

.msui-stage-stage-card-header, .msui-stage-stage-card-footer {
  box-sizing: border-box;
  min-width: 0;
  height: calc(9 * var(--msui-unit));
  padding: 0 var(--msui-surface-pad);
  align-items: center;
  display: flex;

  & button {
    --msui-button-height: calc(7 * var(--msui-unit));
  }

  & button[aria-expanded="true"]:not(:hover, :active) {
    background: none;
  }
}

.msui-stage-stage-card-title {
  min-width: 0;
  padding-inline: var(--msui-space-2);
  font-weight: var(--msui-weight-strong);
  text-overflow: ellipsis;
  white-space: nowrap;
  flex: auto;
  overflow: hidden;
}

.msui-stage-stage-card-body {
  min-height: 0;

  &[hidden] {
    display: none;
  }
}

.msui-stage-stage-card-content {
  padding: 0 var(--msui-space-3) var(--msui-space-2);
  color: var(--msui-text-muted);
  overflow-wrap: anywhere;
}

.msui-stage-stage-card-footer {
  gap: var(--msui-space-1);

  &[hidden] {
    display: none;
  }
}
}
`);
