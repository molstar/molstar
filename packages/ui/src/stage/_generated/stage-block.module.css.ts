/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from stage-block.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'block': 'msui-stage-stage-block-block',
  'words': 'msui-stage-stage-block-words',
} as const;

defineStyles('stage/stage-block.module.css', `@layer msui.components {
.msui-stage-stage-block-block {
  --msui-header: calc(7 * var(--msui-unit));
  box-sizing: border-box;
  align-items: center;
  gap: var(--msui-space-1);
  width: max-content;
  max-width: 100%;
  height: calc(9 * var(--msui-unit));
  padding: 0 var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
  color: var(--msui-text);
  flex: none;
  display: flex;

  & button {
    --msui-button-height: calc(7 * var(--msui-unit));
  }

  & [role="toolbar"], & [role="toolbar"] > [role="group"] {
    box-shadow: none;
    background: none;
    padding: 0;
  }
}

.msui-stage-stage-block-words {
  min-width: 0;
  padding-inline: var(--msui-space-2);
  text-overflow: ellipsis;
  white-space: nowrap;
  overflow: hidden;

  button + & {
    padding-inline-start: 0;
  }
}
}
`);
