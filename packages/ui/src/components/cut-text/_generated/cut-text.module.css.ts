/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from cut-text.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'cut': 'msui-cut-text-cut',
  'whole': 'msui-cut-text-whole',
} as const;

defineStyles('components/cut-text/cut-text.module.css', `@layer msui.components {
.msui-cut-text-cut {
  text-overflow: ellipsis;
  white-space: nowrap;
  min-width: 0;
  display: block;
  position: relative;
  overflow: hidden;

  &[data-cut] {
    text-overflow: clip;
  }

  &[data-cut]:before {
    content: attr(data-cut) / "";
    position: absolute;
    inset-inline-start: 0;
  }
}

.msui-cut-text-cut[data-cut] > .msui-cut-text-whole {
  opacity: 0;
}
}
`);
