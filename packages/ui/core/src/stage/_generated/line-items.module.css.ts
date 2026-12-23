/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from line-items.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'empty': 'msui-stage-line-items-empty',
  'form': 'msui-stage-line-items-form',
  'summary': 'msui-stage-line-items-summary',
} as const;

defineStyles('stage/line-items.module.css', `@layer msui.components {
.msui-stage-line-items-form {
  flex: auto;
  align-items: center;
  min-width: 0;
  display: flex;

  &[hidden] {
    display: none;
  }
}

.msui-stage-line-items-summary {
  flex: 0 auto;
}

.msui-stage-line-items-empty {
  min-width: 0;
  padding-inline: var(--msui-space-1);
  flex: auto;
  align-items: center;
  display: flex;
}

.msui-stage-line-items-form.msui-stage-line-items-form.msui-stage-line-items-form > [role="toolbar"] > [role="group"] {
  box-shadow: none;
  background: none;
  padding: 0;
}
}
`);
