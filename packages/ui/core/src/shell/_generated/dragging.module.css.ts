/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from dragging.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
} as const;

defineStyles('shell/dragging.module.css', `@layer msui.components {
[data-msui-drags] :is([data-rail-button][data-ref], [data-edge-button], [data-msui-view] > header, [data-msui-view-handle]) {
  touch-action: none;
}

[data-msui-drags] [role="tablist"] > [role="tab"][data-ref]:not([data-rail-button]) {
  touch-action: pan-x;
}
}
`);
