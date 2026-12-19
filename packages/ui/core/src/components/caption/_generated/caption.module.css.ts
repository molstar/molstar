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
  display: flex;
}

.msui-caption-label {
  color: var(--msui-text-muted);
  white-space: nowrap;
  flex: none;
}

.msui-caption-value {
  min-width: 0;
  color: var(--msui-text);
  font-weight: var(--msui-weight-strong);
  white-space: nowrap;
  mask-image: linear-gradient(to right, #000 calc(100% - var(--msui-fade)), transparent);
  flex: 0 auto;
  animation-name: msui-fade-overflow;
  animation-fill-mode: both;
  animation-timeline: scroll(self inline);
  overflow: hidden;

  &:empty {
    display: none;
  }
}
}
`);
