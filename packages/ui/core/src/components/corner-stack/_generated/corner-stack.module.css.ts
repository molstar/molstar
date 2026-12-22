/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from corner-stack.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'more': 'msui-corner-stack-more',
  'own': 'msui-corner-stack-own',
  'part': 'msui-corner-stack-part',
  'stack': 'msui-corner-stack-stack',
} as const;

defineStyles('components/corner-stack/corner-stack.module.css', `@layer msui.components {
.msui-corner-stack-stack {
  align-items: flex-end;
  gap: var(--msui-space-1);
  pointer-events: none;
  flex-direction: column;
  display: flex;

  &[data-corner$="left"] {
    align-items: flex-start;
  }

  &[data-corner^="bottom"] {
    flex-direction: column-reverse;
  }
}

.msui-corner-stack-own, .msui-corner-stack-part, .msui-corner-stack-more {
  pointer-events: auto;
  max-width: 100%;
  display: flex;
}
}
`);
