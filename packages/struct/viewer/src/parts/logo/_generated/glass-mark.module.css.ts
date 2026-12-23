/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from glass-mark.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '@molstar/ui/styles/registry';

export const classes = {
  'canvas': 'msui-struct-glass-mark-canvas',
  'mark': 'msui-struct-glass-mark-mark',
} as const;

defineStyles('struct/parts/logo/glass-mark.module.css', `@layer msui.components {
.msui-struct-glass-mark-mark {
  vertical-align: middle;
  -webkit-user-select: none;
  user-select: none;
  -webkit-tap-highlight-color: transparent;
  flex: none;
  display: inline-block;
  position: relative;
}

.msui-struct-glass-mark-canvas {
  pointer-events: none;
  position: absolute;
}
}
`);
