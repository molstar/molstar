/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * Developed in collaboration with Anyfold <https://anyfold.ai/>
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from status.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '@molstar/prism-ui/styles/registry';

export const classes = {
  'error': 'msp-viewer-status-error',
  'errors': 'msp-viewer-status-errors',
  'status': 'msp-viewer-status-status',
} as const;

defineStyles('viewer/features/canvas-settings/status.module.css', `@layer msp.components {
.msp-viewer-status-status {
  gap: var(--msp-space-1);
  margin: var(--msp-space-1) 0 0;
  color: var(--msp-color-text-muted);
  font-size: var(--msp-font-size-xs);
  line-height: 1.45;
  display: grid;
}

.msp-viewer-status-error {
  color: var(--msp-color-danger);
}

.msp-viewer-status-errors {
  gap: var(--msp-space-1);
  font-family: var(--msp-font-mono);
  margin: 0;
  padding: 0;
  list-style: none;
  display: grid;
}
}
`);
