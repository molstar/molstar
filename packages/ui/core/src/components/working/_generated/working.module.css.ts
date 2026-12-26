/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from working.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'spin': 'msui-working-spin',
  'spinner': 'msui-working-spinner',
} as const;

defineStyles('components/working/working.module.css', `@layer msui.components {
.msui-working-spinner {
  display: inline-flex;

  & > svg {
    animation: .9s linear infinite msui-working-spin;
  }

  &[data-progress] {
    width: var(--msui-icon-size, var(--msui-icon));
    height: var(--msui-icon-size, var(--msui-icon));
    background: conic-gradient(currentColor var(--msui-progress), color-mix(in srgb, currentColor, transparent 75%) 0);
    mask: radial-gradient(closest-side, #0000 calc(100% - 2.5px), #000 calc(100% - 2px) calc(100% - .5px), #0000);

    & > svg {
      display: none;
    }
  }
}

[data-spinner="slot"] > :not(.msui-working-spinner) {
  display: none !important;
}

:where([data-spinner="over"]) {
  position: relative;
}

[data-spinner="over"] > .msui-working-spinner {
  color: var(--msui-text-muted);
  justify-content: center;
  align-items: center;
  margin: auto;
  position: absolute;
  inset: 0;
}

[data-spinner="over"] {
  color: #0000 !important;
}

[data-spinner="after"] > .msui-working-spinner {
  --msui-icon-size: var(--msui-icon-sm);
  vertical-align: middle;
  color: var(--msui-text-muted);
  margin-inline-start: var(--msui-space-1);
}

@keyframes msui-working-spin {
  to {
    transform: rotate(360deg);
  }
}

@media (prefers-reduced-motion: reduce) {
  .msui-working-spinner > svg {
    animation-duration: 2.7s;
  }
}
}
`);
