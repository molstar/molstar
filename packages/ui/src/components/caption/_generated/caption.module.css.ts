/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from caption.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'caption': 'msui-caption-caption',
  'label': 'msui-caption-label',
  'value': 'msui-caption-value',
} as const;

defineStyles('components/caption/caption.module.css', `@layer msui.components {
.msui-caption-caption {
  column-gap: var(--msui-space-2);
  min-width: 0;
  font-size: var(--msui-text-sm);
  line-height: var(--msui-leading-sm);
  flex-wrap: wrap;
  display: flex;
}

.msui-caption-label {
  color: var(--msui-text-muted);
  white-space: nowrap;
}

.msui-caption-value {
  color: var(--msui-text);
  font-weight: var(--msui-weight-strong);
  white-space: nowrap;

  &:empty {
    display: none;
  }
}
}
`);
