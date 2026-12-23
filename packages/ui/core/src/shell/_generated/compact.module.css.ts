/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from compact.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'bar': 'msui-shell-compact-bar',
  'button': 'msui-shell-compact-button',
  'compact': 'msui-shell-compact-compact',
  'content': 'msui-shell-compact-content',
  'label': 'msui-shell-compact-label',
  'sheet': 'msui-shell-compact-sheet',
  'tabs': 'msui-shell-compact-tabs',
} as const;

defineStyles('shell/compact.module.css', `@layer msui.components {
.msui-shell-compact-compact {
  flex-direction: column;
  flex: auto;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-shell-compact-sheet {
  background: var(--msui-surface);
  min-height: 0;
  box-shadow: inset 0 1px 0 var(--msui-shell-line);
  flex-direction: column;
  flex: 0 0 min(45cqh, 420px);
  display: flex;

  &[data-open="false"] {
    flex-basis: auto;
  }
}

.msui-shell-compact-content {
  flex: auto;
  min-height: 0;
  display: flex;

  &[hidden] {
    display: none;
  }
}

.msui-shell-compact-bar {
  --msui-icon-size: var(--msui-icon);
  height: calc(11 * var(--msui-unit));
  padding-inline: var(--msui-surface-pad);
  box-shadow: inset 0 1px 0 var(--msui-shell-line);
  flex: none;
  align-items: stretch;
  display: flex;
}

.msui-shell-compact-tabs {
  display: contents;
}

.msui-shell-compact-button {
  min-width: calc(11 * var(--msui-unit));
  padding-inline: calc(var(--msui-unit) / 2);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-xs);
  line-height: var(--msui-leading-xs);
  flex-direction: column;
  flex: auto;
  justify-content: center;
  align-items: center;
  gap: 0;
  display: flex;

  &[aria-expanded="true"] {
    color: var(--msui-text);
  }

  &[aria-selected="true"] {
    color: var(--msui-accent);
  }
}

.msui-shell-compact-label {
  max-width: 100%;
}
}
`);
