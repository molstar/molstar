/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from tabs.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../../styles/registry.js';

export const classes = {
  'bar': 'msui-tabs-bar',
  'fallback': 'msui-tabs-fallback',
  'label': 'msui-tabs-label',
  'list': 'msui-tabs-list',
  'menu': 'msui-tabs-menu',
  'more': 'msui-tabs-more',
  'panel': 'msui-tabs-panel',
  'panels': 'msui-tabs-panels',
  'tab': 'msui-tabs-tab',
  'tabs': 'msui-tabs-tabs',
} as const;

defineStyles('components/tabs/tabs.module.css', `@layer msui.components {
.msui-tabs-tabs {
  --msui-tabs-height: calc(7 * var(--msui-unit));
  flex-direction: column;
  min-width: 0;
  min-height: 0;
  display: flex;
}

.msui-tabs-bar {
  min-width: 0;
  height: var(--msui-tabs-height);
  flex: none;
  align-items: stretch;
  display: flex;
  overflow: hidden;
}

.msui-tabs-list {
  flex: 0 auto;
  min-width: 0;
  display: flex;

  [data-narrow] > & {
    display: none;
  }
}

.msui-tabs-tab {
  --msui-icon-size: var(--msui-icon);
  justify-content: center;
  align-items: center;
  gap: var(--msui-icon-gap);
  padding-inline: var(--msui-space-2);
  color: var(--msui-text-muted);
  font-size: var(--msui-text-sm);
  font-weight: var(--msui-weight-title);
  white-space: nowrap;
  cursor: pointer;
  flex: none;
  display: flex;

  &:hover:not([aria-disabled="true"]) {
    color: var(--msui-text);
  }

  &[aria-selected="true"] {
    color: var(--msui-text);
    box-shadow: inset 0 -2px 0 var(--msui-accent);
  }

  &[aria-disabled="true"] {
    color: color-mix(in oklab, var(--msui-text-subtle), transparent 50%);
    cursor: default;
  }

  &[data-overflow] {
    display: none;
  }

  [data-icons] & {
    width: var(--msui-tabs-height);
    padding: 0;
  }
}

.msui-tabs-label {
  min-width: 0;
}

.msui-tabs-more {
  width: var(--msui-tabs-height);
  color: var(--msui-text-muted);
  flex: none;
  justify-content: center;
  align-items: center;
  display: flex;

  &:hover {
    color: var(--msui-text);
  }

  &[hidden] {
    display: none;
  }

  [dir="rtl"] & > svg {
    transform: scaleX(-1);
  }
}

.msui-tabs-fallback {
  flex: auto;
  align-self: center;
  min-width: 0;
  display: none;

  & > *, [data-narrow] > & {
    display: block;
  }
}

.msui-tabs-panels {
  flex-direction: column;
  flex: auto;
  min-height: 0;
  display: flex;
}

.msui-tabs-panel {
  flex: auto;
  min-height: 0;
}

.msui-tabs-menu {
  display: grid;
}
}
`);
