/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Generated from toolbar-line.module.css by scripts/css.mjs; do not edit.

import { defineStyles } from '../../styles/registry.js';

export const classes = {
  'chip': 'msui-stage-toolbar-line-chip',
  'empty': 'msui-stage-toolbar-line-empty',
  'field': 'msui-stage-toolbar-line-field',
  'fields': 'msui-stage-toolbar-line-fields',
  'line': 'msui-stage-toolbar-line-line',
  'more': 'msui-stage-toolbar-line-more',
  'options': 'msui-stage-toolbar-line-options',
  'segment': 'msui-stage-toolbar-line-segment',
  'subject': 'msui-stage-toolbar-line-subject',
  'summary': 'msui-stage-toolbar-line-summary',
  'view': 'msui-stage-toolbar-line-view',
  'viewPart': 'msui-stage-toolbar-line-viewPart',
} as const;

defineStyles('stage/toolbar-line.module.css', `@layer msui.components {
.msui-stage-toolbar-line-line {
  align-items: stretch;
  gap: var(--msui-space-2);
  pointer-events: none;
  flex: auto;
  min-width: 0;
  height: 100%;
  display: flex;
  overflow: visible;
}

.msui-stage-toolbar-line-segment {
  display: flex;

  &[hidden] {
    display: none;
  }

  pointer-events: auto;
  flex: none;
  align-items: center;
  min-width: 0;

  & [data-toolbar-button] {
    --msui-header: calc(7 * var(--msui-unit));
  }
}

.msui-stage-toolbar-line-options {
  gap: var(--msui-space-1);
  padding: 0 var(--msui-surface-pad);
  border-radius: var(--msui-radius-lg);
  background: var(--msui-surface-raised);
  box-shadow: inset 0 0 0 1px var(--msui-line),
    var(--msui-shadow-float);
  flex: 0 auto;
  overflow: clip;
}

.msui-stage-toolbar-line-field {
  white-space: nowrap;
  flex: none;
  align-items: center;
  min-width: 0;
  display: flex;
  overflow: clip;
}

.msui-stage-toolbar-line-options[data-stretch] {
  flex: auto;
}

.msui-stage-toolbar-line-options:not([data-stretch]) > .msui-stage-toolbar-line-subject {
  flex: 0 auto;
}

.msui-stage-toolbar-line-empty {
  min-width: 0;
  padding-inline: var(--msui-space-1);
  flex: auto;
  align-items: center;
  display: flex;
}

.msui-stage-toolbar-line-options[data-stretch]:has( > .msui-stage-toolbar-line-subject[hidden]) {
  flex: 0 auto;
}

.msui-stage-toolbar-line-subject {
  --msui-button-height: calc(7 * var(--msui-unit));
  flex: auto;
  align-items: center;
  display: flex;

  &[hidden] {
    display: none;
  }
}

.msui-stage-toolbar-line-summary {
  flex: 0 auto;
}

.msui-stage-toolbar-line-options > :is(.msui-stage-toolbar-line-subject, .msui-stage-toolbar-line-more):not([hidden]):has( ~ .msui-stage-toolbar-line-fields:not([hidden]) > :not([hidden])):after {
  content: "";
  width: 1px;
  height: var(--msui-icon);
  margin-inline: var(--msui-space-1);
  background: var(--msui-line-strong);
  flex: none;
  align-self: center;
}

.msui-stage-toolbar-line-fields {
  display: contents;

  &[hidden] {
    display: none;
  }
}

.msui-stage-toolbar-line-view {
  margin-left: auto;
}

.msui-stage-toolbar-line-chip, .msui-stage-toolbar-line-more {
  flex: none;
}

.msui-stage-toolbar-line-options .msui-stage-toolbar-line-more > *, .msui-stage-toolbar-line-options .msui-stage-toolbar-line-more [role="group"] {
  box-shadow: none;
  background: none;
  padding: 0;
}

.msui-stage-toolbar-line-segment {
  transition: opacity var(--msui-exit);
}

.msui-stage-toolbar-line-line[data-idle]:not(:focus-within) .msui-stage-toolbar-line-segment {
  opacity: 0;
  pointer-events: none;
}

@media (prefers-reduced-motion: reduce) {
  .msui-stage-toolbar-line-line[data-idle]:not(:focus-within) .msui-stage-toolbar-line-segment {
    opacity: 1;
    pointer-events: auto;
  }
}

.msui-stage-toolbar-line-viewPart {
  display: flex;
}

.msui-stage-toolbar-line-viewPart[hidden], .msui-stage-toolbar-line-more[hidden] {
  display: none;
}

.msui-stage-toolbar-line-line [role="toolbar"][aria-orientation][data-grouping="separators"][data-elevated] > [role="group"]:not([aria-label]):before {
  content: none;
}
}
`);
